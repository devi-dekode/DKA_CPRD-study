


################################ Modelling  ####################################
################################ Full cohort ###################################
################################### CA  ########################################




library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA.csv")

data <- data %>%
  filter(!is.na(SEX), SEX != "I")
table(data$SEX)

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)

############################ Smoking variable together ##############
library(dplyr)
library(lubridate)

data <- data %>%
  mutate(
    # Convert date variables from YMD format
    D_CurSmoker   = ymd(BD_MEDI.CURRENT_SMOKER_FINAL27),
    D_ExSmoker    = ymd(BD_MEDI.EX_SMOKER_V226),
    D_NeverSmoker = ymd(BD_MEDI.NEVER_SMOKER28)
  ) %>%
  rowwise() %>%
  mutate(
    # Latest smoking-related date
    D_Smoking = {
      dates <- c(D_CurSmoker, D_ExSmoker, D_NeverSmoker)
      if (all(is.na(dates))) as.Date(NA) else max(dates, na.rm = TRUE)
    },
    
    # Smoking status based on most recent smoking record
    Smoker = case_when(
      !is.na(D_Smoking) & D_NeverSmoker == D_Smoking ~ 1,
      !is.na(D_Smoking) & D_ExSmoker == D_Smoking    ~ 2,
      !is.na(D_Smoking) & D_CurSmoker == D_Smoking   ~ 3,
      TRUE ~ NA_real_
    ),
    
    # If any smoking record is present, never-smoker is replaced by ex-smoker
    Smoker = if_else(
      Smoker == 1 & (!is.na(D_ExSmoker) | !is.na(D_CurSmoker)),
      2,
      Smoker
    ),
    
    # Recode with labels
    COV_SmokingStatus = case_when(
      Smoker == 1 ~ "Never Smoked",
      Smoker == 2 ~ "Ex-Smoker",
      Smoker == 3 ~ "Current Smoker",
      is.na(Smoker) ~ "Smoking data missing"
    ),
    
    COV_SmokingStatus = factor(
      COV_SmokingStatus,
      levels = c(
        "Never Smoked",
        "Ex-Smoker",
        "Current Smoker",
        "Smoking data missing"
      )
    )
  ) %>%
  ungroup()

# Frequency table
table(data$COV_SmokingStatus, useNA = "ifany")

parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}

data <- data %>%
  mutate(
    type1_date = parse_any_date(EXPOSED_TYPE1DM_11_3_21_BIRM_CAM_DATE),
    type2_date = parse_any_date(EXPOSED_TYPE2DIABETES_DATE),
    
    type = case_when(
      is.na(type1_date) & is.na(type2_date) ~ "Other",
      !is.na(type1_date) &  is.na(type2_date) ~ "type1",
      is.na(type1_date) & !is.na(type2_date) ~ "type2",
      
      # Choose which type based on which date is EARLIER:
      type1_date < type2_date ~ "type1",
      type2_date < type1_date ~ "type2",
      TRUE ~ "Other"
    )
  ) %>%
  dplyr::select(-type1_date, -type2_date)



data <- subset(data, B_ATRIALFLUTTER_KOO == 0)  # keep only those at risk for incident CA
data <- subset(data, B_ATRIAL_FIBRILLATION == 0)  # keep only those at risk for incident CA


# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"

#data$SEX <- ifelse(is.na(data$SEX), "I", data$SEX)

data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")

data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

data$type <- as.factor(data$type)
data$type <- relevel(data$type, ref = "type1")

data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")

data$COV_SmokingStatus <- as.factor(data$COV_SmokingStatus)
data$COV_SmokingStatus <- relevel(data$COV_SmokingStatus, ref = "Never Smoked")



hist(data$Days_Diabetes_to_Index/365.25)
summary(data$Days_Diabetes_to_Index/365.25)

data$Diabetes_duration <- data$Days_Diabetes_to_Index/365.25


## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group","type","Diabetes_duration","COV_SmokingStatus",
  "GFR","SEX","IMD","ETHNICITY",
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

## ---- 1) Clean data + create offset ----
##  CA_PY ,O_CA
df0 <- data %>%
  mutate(
    O_CA  = as.integer(O_CA),
    CA_PY = suppressWarnings(as.numeric(CA_PY))
  ) %>%
  filter(
    is.finite(O_CA), O_CA %in% c(0L, 1L),
    is.finite(CA_PY), CA_PY > 0
  ) %>%
  mutate(
    log_CA_PY = log(CA_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group","type"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_CA ~ Exposed + offset(log_CA_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_CA ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_CA_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("CA_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "CA_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "CA_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("CA_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()


##    7---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c(
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","type","COV_SmokingStatus", "", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("CA_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()



################################ Modelling  ####################################
################################ Full cohort ###################################
################################### Mortality  #################################




library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA.csv")

data <- data %>%
  filter(!is.na(SEX), SEX != "I")
table(data$SEX)

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)

data <- data %>%
  mutate(
    # Convert date variables from YMD format
    D_CurSmoker   = ymd(BD_MEDI.CURRENT_SMOKER_FINAL27),
    D_ExSmoker    = ymd(BD_MEDI.EX_SMOKER_V226),
    D_NeverSmoker = ymd(BD_MEDI.NEVER_SMOKER28)
  ) %>%
  rowwise() %>%
  mutate(
    # Latest smoking-related date
    D_Smoking = {
      dates <- c(D_CurSmoker, D_ExSmoker, D_NeverSmoker)
      if (all(is.na(dates))) as.Date(NA) else max(dates, na.rm = TRUE)
    },
    
    # Smoking status based on most recent smoking record
    Smoker = case_when(
      !is.na(D_Smoking) & D_NeverSmoker == D_Smoking ~ 1,
      !is.na(D_Smoking) & D_ExSmoker == D_Smoking    ~ 2,
      !is.na(D_Smoking) & D_CurSmoker == D_Smoking   ~ 3,
      TRUE ~ NA_real_
    ),
    
    # If any smoking record is present, never-smoker is replaced by ex-smoker
    Smoker = if_else(
      Smoker == 1 & (!is.na(D_ExSmoker) | !is.na(D_CurSmoker)),
      2,
      Smoker
    ),
    
    # Recode with labels
    SmokingStatus = case_when(
      Smoker == 1 ~ "Never Smoked",
      Smoker == 2 ~ "Ex-Smoker",
      Smoker == 3 ~ "Current Smoker",
      is.na(Smoker) ~ "Missing"
    ),
    
    SmokingStatus = factor(
      SmokingStatus,
      levels = c(
        "Never Smoked",
        "Ex-Smoker",
        "Current Smoker",
        "Missing"
      )
    )
  ) %>%
  ungroup()

# Frequency table
table(data$SmokingStatus, useNA = "ifany")

############################################################

parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}

data <- data %>%
  mutate(
    type1_date = parse_any_date(EXPOSED_TYPE1DM_11_3_21_BIRM_CAM_DATE),
    type2_date = parse_any_date(EXPOSED_TYPE2DIABETES_DATE),
    
    type = case_when(
      is.na(type1_date) & is.na(type2_date) ~ "Other",
      !is.na(type1_date) &  is.na(type2_date) ~ "type1",
      is.na(type1_date) & !is.na(type2_date) ~ "type2",
      
      # Choose which type based on which date is EARLIER:
      type1_date < type2_date ~ "type1",
      type2_date < type1_date ~ "type2",
      TRUE ~ "Other"
    )
  ) %>%
  dplyr::select(-type1_date, -type2_date)



# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"


data$SEX <- factor(trimws(data$SEX), levels = c("M", "F"))
data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")

data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

data$type <- as.factor(data$type)
data$type <- relevel(data$type, ref = "type1")

data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")

data$SmokingStatus <- as.factor(data$SmokingStatus)
data$SmokingStatus <- relevel(data$SmokingStatus, ref = "Never Smoked")

hist(data$Days_Diabetes_to_Index/365.25)
summary(data$Days_Diabetes_to_Index/365.25)

data$Diabetes_duration <- data$Days_Diabetes_to_Index/365.25

## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group","type", "Diabetes_duration", "SmokingStatus",
  "GFR","SEX","IMD","ETHNICITY",
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

## ---- 1) Clean data + create offset ----
df0 <- data %>%
  mutate(
    O_Death  = as.integer(O_Death),
    Death_PY = suppressWarnings(as.numeric(Death_PY))
  ) %>%
  filter(
    is.finite(O_Death), O_Death %in% c(0L, 1L),
    is.finite(Death_PY), Death_PY > 0
  ) %>%
  mutate(
    log_Death_PY = log(Death_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group","type"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_Death ~ Exposed + offset(log_Death_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_Death ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_Death_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("Death_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "Death_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "Death_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("Death_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()


## ---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c(
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","type","SmokingStatus","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("Death_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()


################################ Modelling  ####################################
################################ Full cohort ###################################
################################### Dialysis  ##################################




library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA.csv")

data <- data %>%
  filter(!is.na(SEX), SEX != "I")

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)

parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}


data <- subset(data, B_DIALYSIS_MM_BIRM_CAM == 0)  # keep only those at risk for incident DIALYSIS




# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"

data$SEX <- ifelse(is.na(data$SEX), "I", data$SEX)
data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")


data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

#data$type <- as.factor(data$type)
#data$type <- relevel(data$type, ref = "type1")

data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")



## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group",
  "GFR","SEX","IMD","ETHNICITY",
  "Heart failure",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

## ---- 1) Clean data + create offset ----
###  Dialysis_PY,O_Dialysis

df0 <- data %>%
  mutate(
    O_Dialysis  = as.integer(O_Dialysis),
    Dialysis_PY = suppressWarnings(as.numeric(Dialysis_PY))
  ) %>%
  filter(
    is.finite(O_Dialysis), O_Dialysis %in% c(0L, 1L),
    is.finite(Dialysis_PY), Dialysis_PY > 0
  ) %>%
  mutate(
    log_Dialysis_PY = log(Dialysis_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_Dialysis ~ Exposed + offset(log_Dialysis_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_Dialysis ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_Dialysis_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("Dialysis_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "Dialysis_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "Dialysis_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("Dialysis_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()

## ---- 7) Forest plot B: Full adjusted model (all covariates), grouped by predictor ----
## ---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c(
  "Heart failure",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("Dialysis_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()



## ---- 8) Quick descriptive checks (optional) ----
cat("\n===== Model diagnostics (descriptive) =====\n")

disp_fun <- function(fit) {
  pearson_chisq <- sum(residuals(fit, type = "pearson")^2)
  pearson_chisq / fit$df.residual
}

cat("N used (Exposed only):", nobs(m_exposed$fit), "\n")
cat("N used (Full):", nobs(m_full$fit), "\n")
cat("Deaths (in df0):", sum(df0$O_Death == 1), "\n")

cat("Poisson dispersion (phi) Exposed only:", disp_fun(m_exposed$fit), "\n")
cat("Poisson dispersion (phi) Full:", disp_fun(m_full$fit), "\n")



################################ Modelling  ####################################
################################ Full cohort ###################################
################################### HF  ########################################




library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA.csv")

data <- data %>%
  filter(!is.na(SEX), SEX != "I")

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)



data <- data %>%
  mutate(
    # Convert date variables from YMD format
    D_CurSmoker   = ymd(BD_MEDI.CURRENT_SMOKER_FINAL27),
    D_ExSmoker    = ymd(BD_MEDI.EX_SMOKER_V226),
    D_NeverSmoker = ymd(BD_MEDI.NEVER_SMOKER28)
  ) %>%
  rowwise() %>%
  mutate(
    # Latest smoking-related date
    D_Smoking = {
      dates <- c(D_CurSmoker, D_ExSmoker, D_NeverSmoker)
      if (all(is.na(dates))) as.Date(NA) else max(dates, na.rm = TRUE)
    },
    
    # Smoking status based on most recent smoking record
    Smoker = case_when(
      !is.na(D_Smoking) & D_NeverSmoker == D_Smoking ~ 1,
      !is.na(D_Smoking) & D_ExSmoker == D_Smoking    ~ 2,
      !is.na(D_Smoking) & D_CurSmoker == D_Smoking   ~ 3,
      TRUE ~ NA_real_
    ),
    
    # If any smoking record is present, never-smoker is replaced by ex-smoker
    Smoker = if_else(
      Smoker == 1 & (!is.na(D_ExSmoker) | !is.na(D_CurSmoker)),
      2,
      Smoker
    ),
    
    # Recode with labels
    SmokingStatus = case_when(
      Smoker == 1 ~ "Never Smoked",
      Smoker == 2 ~ "Ex-Smoker",
      Smoker == 3 ~ "Current Smoker",
      is.na(Smoker) ~ "Missing"
    ),
    
    SmokingStatus = factor(
      SmokingStatus,
      levels = c(
        "Never Smoked",
        "Ex-Smoker",
        "Current Smoker",
        "Missing"
      )
    )
  ) %>%
  ungroup()

# Frequency table
table(data$SmokingStatus, useNA = "ifany")


parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}

data <- data %>%
  mutate(
    type1_date = parse_any_date(EXPOSED_TYPE1DM_11_3_21_BIRM_CAM_DATE),
    type2_date = parse_any_date(EXPOSED_TYPE2DIABETES_DATE),
    
    type = case_when(
      is.na(type1_date) & is.na(type2_date) ~ "Other",
      !is.na(type1_date) &  is.na(type2_date) ~ "type1",
      is.na(type1_date) & !is.na(type2_date) ~ "type2",
      
      # Choose which type based on which date is EARLIER:
      type1_date < type2_date ~ "type1",
      type2_date < type1_date ~ "type2",
      TRUE ~ "Other"
    )
  ) %>%
  dplyr::select(-type1_date, -type2_date)



data <- subset(data, B_HF_BHAM_CAM_FINAL_V3 == 0)  # keep only those at risk for incident HF



# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"

data$SEX <- ifelse(is.na(data$SEX), "I", data$SEX)
data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")

data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

data$type <- as.factor(data$type)
data$type <- relevel(data$type, ref = "type1")

data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")

data$SmokingStatus <- as.factor(data$SmokingStatus)
data$SmokingStatus <- relevel(data$SmokingStatus, ref = "Never Smoked")


hist(data$Days_Diabetes_to_Index/365.25)
summary(data$Days_Diabetes_to_Index/365.25)

data$Diabetes_duration <- data$Days_Diabetes_to_Index/365.25

## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group","type","Diabetes_duration","SmokingStatus",
  "GFR","SEX","IMD","ETHNICITY",
  "Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

## ---- 1) Clean data + create offset ----
### HF_PY,O_HF
df0 <- data %>%
  mutate(
    O_HF  = as.integer(O_HF),
    HF_PY = suppressWarnings(as.numeric(HF_PY))
  ) %>%
  filter(
    is.finite(O_HF), O_HF %in% c(0L, 1L),
    is.finite(HF_PY), Death_PY > 0
  ) %>%
  mutate(
    log_HF_PY = log(HF_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group","type"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_HF ~ Exposed + offset(log_HF_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_HF ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_HF_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("HF_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "HF_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "HF_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("HF_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()

## ---- 7) Forest plot B: Full adjusted model (all covariates), grouped by predictor ----
## ---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c("Dialysis",
                 "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
                 "Atrial flutter","Atrial fibrillation",
                 "Stroke unspecified","Haemorrhagic stroke",
                 "Transient ischaemic stroke"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","type","SmokingStatus","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("HF_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()




################################ Modelling  ####################################
################################ Full cohort ###################################
################################### IHD  #######################################




library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA.csv")

data <- data %>%
  filter(!is.na(SEX), SEX != "I")

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)


data <- data %>%
  mutate(
    # Convert date variables from YMD format
    D_CurSmoker   = ymd(BD_MEDI.CURRENT_SMOKER_FINAL27),
    D_ExSmoker    = ymd(BD_MEDI.EX_SMOKER_V226),
    D_NeverSmoker = ymd(BD_MEDI.NEVER_SMOKER28)
  ) %>%
  rowwise() %>%
  mutate(
    # Latest smoking-related date
    D_Smoking = {
      dates <- c(D_CurSmoker, D_ExSmoker, D_NeverSmoker)
      if (all(is.na(dates))) as.Date(NA) else max(dates, na.rm = TRUE)
    },
    
    # Smoking status based on most recent smoking record
    Smoker = case_when(
      !is.na(D_Smoking) & D_NeverSmoker == D_Smoking ~ 1,
      !is.na(D_Smoking) & D_ExSmoker == D_Smoking    ~ 2,
      !is.na(D_Smoking) & D_CurSmoker == D_Smoking   ~ 3,
      TRUE ~ NA_real_
    ),
    
    # If any smoking record is present, never-smoker is replaced by ex-smoker
    Smoker = if_else(
      Smoker == 1 & (!is.na(D_ExSmoker) | !is.na(D_CurSmoker)),
      2,
      Smoker
    ),
    
    # Recode with labels
    SmokingStatus = case_when(
      Smoker == 1 ~ "Never Smoked",
      Smoker == 2 ~ "Ex-Smoker",
      Smoker == 3 ~ "Current Smoker",
      is.na(Smoker) ~ "Missing"
    ),
    
    SmokingStatus = factor(
      SmokingStatus,
      levels = c(
        "Never Smoked",
        "Ex-Smoker",
        "Current Smoker",
        "Missing"
      )
    )
  ) %>%
  ungroup()

# Frequency table
table(data$SmokingStatus, useNA = "ifany")


parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}

data <- data %>%
  mutate(
    type1_date = parse_any_date(EXPOSED_TYPE1DM_11_3_21_BIRM_CAM_DATE),
    type2_date = parse_any_date(EXPOSED_TYPE2DIABETES_DATE),
    
    type = case_when(
      is.na(type1_date) & is.na(type2_date) ~ "Other",
      !is.na(type1_date) &  is.na(type2_date) ~ "type1",
      is.na(type1_date) & !is.na(type2_date) ~ "type2",
      
      # Choose which type based on which date is EARLIER:
      type1_date < type2_date ~ "type1",
      type2_date < type1_date ~ "type2",
      TRUE ~ "Other"
    )
  ) %>%
  dplyr::select(-type1_date, -type2_date)



data <- subset(data, B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2 == 0)  # keep only those at risk for incident IHD
data <- subset(data, B_IHD_NOMI_BHAM_CAM == 0)  # keep only those at risk for incident IHD
data <- subset(data, B_MINFARCTION_BHAM_CAM == 0)  # keep only those at risk for incident IHD


# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"

data$SEX <- ifelse(is.na(data$SEX), "I", data$SEX)
data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")

data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

data$type <- as.factor(data$type)
data$type <- relevel(data$type, ref = "type1")

data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")


data$SmokingStatus <- as.factor(data$SmokingStatus)
data$SmokingStatus <- relevel(data$SmokingStatus, ref = "Never Smoked")


hist(data$Days_Diabetes_to_Index/365.25)
summary(data$Days_Diabetes_to_Index/365.25)

data$Diabetes_duration <- data$Days_Diabetes_to_Index/365.25

## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group","type","Diabetes_duration","SmokingStatus",
  "GFR","SEX","IMD","ETHNICITY",
  "Heart failure","Dialysis",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

## ---- 1) Clean data + create offset ----

###  IHD_PY ,O_IHD

df0 <- data %>%
  mutate(
    O_IHD  = as.integer(O_IHD),
    IHD_PY = suppressWarnings(as.numeric(IHD_PY))
  ) %>%
  filter(
    is.finite(O_IHD), O_IHD %in% c(0L, 1L),
    is.finite(IHD_PY), IHD_PY > 0
  ) %>%
  mutate(
    log_IHD_PY = log(IHD_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group","type"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_IHD ~ Exposed + offset(log_IHD_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_IHD ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_IHD_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("IHD_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "IHD_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "IHD_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("IHD_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()

## ---- 7) Forest plot B: Full adjusted model (all covariates), grouped by predictor ----
## ---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c(
  "Heart failure","Dialysis",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","type","SmokingStatus","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("IHD_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()


################################ Modelling  ####################################
################################ Full cohort ###################################
################################### Stroke  ####################################




library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA.csv")

data <- data %>%
  filter(!is.na(SEX), SEX != "I")

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)


data <- data %>%
  mutate(
    # Convert date variables from YMD format
    D_CurSmoker   = ymd(BD_MEDI.CURRENT_SMOKER_FINAL27),
    D_ExSmoker    = ymd(BD_MEDI.EX_SMOKER_V226),
    D_NeverSmoker = ymd(BD_MEDI.NEVER_SMOKER28)
  ) %>%
  rowwise() %>%
  mutate(
    # Latest smoking-related date
    D_Smoking = {
      dates <- c(D_CurSmoker, D_ExSmoker, D_NeverSmoker)
      if (all(is.na(dates))) as.Date(NA) else max(dates, na.rm = TRUE)
    },
    
    # Smoking status based on most recent smoking record
    Smoker = case_when(
      !is.na(D_Smoking) & D_NeverSmoker == D_Smoking ~ 1,
      !is.na(D_Smoking) & D_ExSmoker == D_Smoking    ~ 2,
      !is.na(D_Smoking) & D_CurSmoker == D_Smoking   ~ 3,
      TRUE ~ NA_real_
    ),
    
    # If any smoking record is present, never-smoker is replaced by ex-smoker
    Smoker = if_else(
      Smoker == 1 & (!is.na(D_ExSmoker) | !is.na(D_CurSmoker)),
      2,
      Smoker
    ),
    
    # Recode with labels
    SmokingStatus = case_when(
      Smoker == 1 ~ "Never Smoked",
      Smoker == 2 ~ "Ex-Smoker",
      Smoker == 3 ~ "Current Smoker",
      is.na(Smoker) ~ "Missing"
    ),
    
    SmokingStatus = factor(
      SmokingStatus,
      levels = c(
        "Never Smoked",
        "Ex-Smoker",
        "Current Smoker",
        "Missing"
      )
    )
  ) %>%
  ungroup()

# Frequency table
table(data$SmokingStatus, useNA = "ifany")


parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}

data <- data %>%
  mutate(
    type1_date = parse_any_date(EXPOSED_TYPE1DM_11_3_21_BIRM_CAM_DATE),
    type2_date = parse_any_date(EXPOSED_TYPE2DIABETES_DATE),
    
    type = case_when(
      is.na(type1_date) & is.na(type2_date) ~ "Other",
      !is.na(type1_date) &  is.na(type2_date) ~ "type1",
      is.na(type1_date) & !is.na(type2_date) ~ "type2",
      
      # Choose which type based on which date is EARLIER:
      type1_date < type2_date ~ "type1",
      type2_date < type1_date ~ "type2",
      TRUE ~ "Other"
    )
  ) %>%
  dplyr::select(-type1_date, -type2_date)



data <- subset(data, B_STROKEUNSPECIFIED_BHAM_CAM_V2 == 0)  # keep only those at risk for incident Stroke
data <- subset(data, B_STROKE_HAEMRGIC_BHAM_CAM_V2 == 0)  # keep only those at risk for incident Stroke
data <- subset(data, B_TRANSIENT_ISCHAEMIC_ATTACK_TIA == 0)  # keep only those at risk for incident Stroke



# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"

data$SEX <- ifelse(is.na(data$SEX), "I", data$SEX)
data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")


data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

data$type <- as.factor(data$type)
data$type <- relevel(data$type, ref = "type1")


data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")

data$SmokingStatus <- as.factor(data$SmokingStatus)
data$SmokingStatus <- relevel(data$SmokingStatus, ref = "Never Smoked")



hist(data$Days_Diabetes_to_Index/365.25)
summary(data$Days_Diabetes_to_Index/365.25)

data$Diabetes_duration <- data$Days_Diabetes_to_Index/365.25


## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group","type","Diabetes_duration","SmokingStatus",
  "GFR","SEX","IMD","ETHNICITY",
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation"
)

## ---- 1) Clean data + create offset ----
### Stroke_PY ,O_Stroke

df0 <- data %>%
  mutate(
    O_Stroke  = as.integer(O_Stroke),
    Stroke_PY = suppressWarnings(as.numeric(Stroke_PY))
  ) %>%
  filter(
    is.finite(O_Stroke), O_Stroke %in% c(0L, 1L),
    is.finite(Stroke_PY), Stroke_PY > 0
  ) %>%
  mutate(
    log_Stroke_PY = log(Stroke_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group","type"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_Stroke ~ Exposed + offset(log_Stroke_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_Stroke ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_Stroke_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("Stroke_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "Stroke_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "Stroke_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("Stroke_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()

## ---- 7) Forest plot B: Full adjusted model (all covariates), grouped by predictor ----
## ---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c(
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","type","SmokingStatus","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("Stroke_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()
################################################################################
################################################################################
################################################################################




################################ Modelling  ####################################
################################ Type1 #########################################
################################### CA  ########################################




library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA_Type1.csv")

data <- data %>%
  filter(!is.na(SEX), SEX != "I")
table(data$SEX)

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)

parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}


data <- subset(data, B_ATRIALFLUTTER_KOO == 0)  # keep only those at risk for incident CA
data <- subset(data, B_ATRIAL_FIBRILLATION == 0)  # keep only those at risk for incident CA


# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"

#data$SEX <- ifelse(is.na(data$SEX), "I", data$SEX)

data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")

data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

#data$type <- as.factor(data$type)
#data$type <- relevel(data$type, ref = "type1")

data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")



## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group",
  "GFR","SEX","IMD","ETHNICITY",
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

## ---- 1) Clean data + create offset ----
##  CA_PY ,O_CA
df0 <- data %>%
  mutate(
    O_CA  = as.integer(O_CA),
    CA_PY = suppressWarnings(as.numeric(CA_PY))
  ) %>%
  filter(
    is.finite(O_CA), O_CA %in% c(0L, 1L),
    is.finite(CA_PY), CA_PY > 0
  ) %>%
  mutate(
    log_CA_PY = log(CA_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_CA ~ Exposed + offset(log_CA_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_CA ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_CA_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("CA_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "CA_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "CA_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("CA_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()


##    7---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c(
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("CA_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()



################################ Modelling  ####################################
################################ Type1 #########################################
################################# Mortality  ###################################




library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA_Type1.csv")

data <- data %>%
  filter(!is.na(SEX), SEX != "I")
table(data$SEX)

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)

parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}



# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"


data$SEX <- factor(trimws(data$SEX), levels = c("M", "F"))
data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")

data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

#data$type <- as.factor(data$type)
#data$type <- relevel(data$type, ref = "type1")

data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")



## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group",
  "GFR","SEX","IMD","ETHNICITY",
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

## ---- 1) Clean data + create offset ----
df0 <- data %>%
  mutate(
    O_Death  = as.integer(O_Death),
    Death_PY = suppressWarnings(as.numeric(Death_PY))
  ) %>%
  filter(
    is.finite(O_Death), O_Death %in% c(0L, 1L),
    is.finite(Death_PY), Death_PY > 0
  ) %>%
  mutate(
    log_Death_PY = log(Death_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_Death ~ Exposed + offset(log_Death_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_Death ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_Death_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("Death_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "Death_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "Death_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("Death_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()

## ---- 7) Forest plot B: Full adjusted model (all covariates), grouped by predictor ----

# Build a mapping: each coefficient -> which predictor (term label) it belongs to
#mm <- model.matrix(m_full$fit)
#assign_vec  <- attr(mm, "assign")
#term_labels <- attr(terms(m_full$fit), "term.labels")

#coef_map <- tibble::tibble(
#  term  = colnames(mm),
#  group = ifelse(assign_vec == 0, "(Intercept)", term_labels[assign_vec]),
#  ord   = seq_along(colnames(mm))  # preserves the model-matrix column order
#) %>%
#  dplyr::filter(term != "(Intercept)")

# Join mapping onto your IRR table and order by predictor (and within predictor)
#full_plot_df <- m_full$table %>%
# dplyr::filter(term != "(Intercept)") %>%
# dplyr::left_join(coef_map, by = "term") %>%
# order by predictor first, then the original coefficient order within predictor
#  dplyr::arrange(factor(group, levels = term_labels), ord) %>%
# set factor levels for plotting (reverse so first appears at top)
#  dplyr::mutate(term = factor(term, levels = rev(term)))

#p_full <- ggplot2::ggplot(full_plot_df, ggplot2::aes(x = IRR, y = term)) +
#  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
#  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
#  ggplot2::geom_point(size = 1.8) +
#  ggplot2::scale_x_log10() +
#  ggplot2::labs(
#    x = "IRR (log scale)",
#    y = NULL,
#    title = "Full adjusted model (Poisson + offset, robust SE)"
#  ) +
#  ggplot2::theme_bw(base_size = 11)

##########################
#p_full <- ggplot2::ggplot(full_plot_df, ggplot2::aes(x = IRR, y = term)) +
#  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
#  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
#  ggplot2::geom_point(size = 1.8) +
#  ggplot2::scale_x_log10() +
#  ggplot2::facet_grid(group ~ ., scales = "free_y", space = "free_y") +
#  ggplot2::labs(x = "IRR (log scale)", y = NULL,
#                title = "Full adjusted model (grouped by covariate)") +
#  ggplot2::theme_bw(base_size = 11)
#############################


## ---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c(
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("Death_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()




################################ Modelling  ####################################
################################ Type1 #########################################
################################# Dialysis  ####################################




library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA_Type1.csv")

data <- data %>%
  filter(!is.na(SEX), SEX != "I")

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)

parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}


data <- subset(data, B_DIALYSIS_MM_BIRM_CAM == 0)  # keep only those at risk for incident DIALYSIS




# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"

data$SEX <- ifelse(is.na(data$SEX), "I", data$SEX)
data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")


data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

#data$type <- as.factor(data$type)
#data$type <- relevel(data$type, ref = "type1")

data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")



## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group",
  "GFR","SEX","IMD","ETHNICITY",
  "Heart failure",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

## ---- 1) Clean data + create offset ----
###  Dialysis_PY,O_Dialysis

df0 <- data %>%
  mutate(
    O_Dialysis  = as.integer(O_Dialysis),
    Dialysis_PY = suppressWarnings(as.numeric(Dialysis_PY))
  ) %>%
  filter(
    is.finite(O_Dialysis), O_Dialysis %in% c(0L, 1L),
    is.finite(Dialysis_PY), Dialysis_PY > 0
  ) %>%
  mutate(
    log_Dialysis_PY = log(Dialysis_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_Dialysis ~ Exposed + offset(log_Dialysis_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_Dialysis ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_Dialysis_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("Dialysis_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "Dialysis_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "Dialysis_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("Dialysis_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()

## ---- 7) Forest plot B: Full adjusted model (all covariates), grouped by predictor ----
## ---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c(
  "Heart failure",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("Dialysis_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()

################################ Modelling  ####################################
################################ Type1 #########################################
################################# HF  ##########################################




library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA_Type1.csv")

data <- data %>%
  filter(!is.na(SEX), SEX != "I")

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)

parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}




data <- subset(data, B_HF_BHAM_CAM_FINAL_V3 == 0)  # keep only those at risk for incident HF



# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"

data$SEX <- ifelse(is.na(data$SEX), "I", data$SEX)
data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")

data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

#data$type <- as.factor(data$type)
#data$type <- relevel(data$type, ref = "type1")

data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")



## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group",
  "GFR","SEX","IMD","ETHNICITY",
  "Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

## ---- 1) Clean data + create offset ----
### HF_PY,O_HF
df0 <- data %>%
  mutate(
    O_HF  = as.integer(O_HF),
    HF_PY = suppressWarnings(as.numeric(HF_PY))
  ) %>%
  filter(
    is.finite(O_HF), O_HF %in% c(0L, 1L),
    is.finite(HF_PY), Death_PY > 0
  ) %>%
  mutate(
    log_HF_PY = log(HF_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_HF ~ Exposed + offset(log_HF_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_HF ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_HF_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("HF_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "HF_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "HF_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("HF_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()

## ---- 7) Forest plot B: Full adjusted model (all covariates), grouped by predictor ----
## ---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c("Dialysis",
                 "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
                 "Atrial flutter","Atrial fibrillation",
                 "Stroke unspecified","Haemorrhagic stroke",
                 "Transient ischaemic stroke"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("HF_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()


################################ Modelling  ####################################
################################ Type1 #########################################
#################################  IHD  ########################################




library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA_Type1.csv")

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)

parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}




data <- subset(data, B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2 == 0)  # keep only those at risk for incident IHD
data <- subset(data, B_IHD_NOMI_BHAM_CAM == 0)  # keep only those at risk for incident IHD
data <- subset(data, B_MINFARCTION_BHAM_CAM == 0)  # keep only those at risk for incident IHD


# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"

data$SEX <- ifelse(is.na(data$SEX), "I", data$SEX)
data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")

data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

#data$type <- as.factor(data$type)
#data$type <- relevel(data$type, ref = "type1")

data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")



## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group",
  "GFR","SEX","IMD","ETHNICITY",
  "Heart failure","Dialysis",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

## ---- 1) Clean data + create offset ----

###  IHD_PY ,O_IHD

df0 <- data %>%
  mutate(
    O_IHD  = as.integer(O_IHD),
    IHD_PY = suppressWarnings(as.numeric(IHD_PY))
  ) %>%
  filter(
    is.finite(O_IHD), O_IHD %in% c(0L, 1L),
    is.finite(IHD_PY), IHD_PY > 0
  ) %>%
  mutate(
    log_IHD_PY = log(IHD_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_IHD ~ Exposed + offset(log_IHD_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_IHD ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_IHD_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("IHD_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "IHD_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "IHD_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("IHD_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()

## ---- 7) Forest plot B: Full adjusted model (all covariates), grouped by predictor ----
## ---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c(
  "Heart failure","Dialysis",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("IHD_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()



################################ Modelling  ####################################
################################ Type1 #########################################
################################# Stroke  ######################################




library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA_Type1.csv")

data <- data %>%
  filter(!is.na(SEX), SEX != "I")

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)

parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}



data <- subset(data, B_STROKEUNSPECIFIED_BHAM_CAM_V2 == 0)  # keep only those at risk for incident Stroke
data <- subset(data, B_STROKE_HAEMRGIC_BHAM_CAM_V2 == 0)  # keep only those at risk for incident Stroke
data <- subset(data, B_TRANSIENT_ISCHAEMIC_ATTACK_TIA == 0)  # keep only those at risk for incident Stroke



# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"

data$SEX <- ifelse(is.na(data$SEX), "I", data$SEX)
data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")


data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

#data$type <- as.factor(data$type)
#data$type <- relevel(data$type, ref = "type1")


data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")



## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group",
  "GFR","SEX","IMD","ETHNICITY",
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation"
)

## ---- 1) Clean data + create offset ----
### Stroke_PY ,O_Stroke

df0 <- data %>%
  mutate(
    O_Stroke  = as.integer(O_Stroke),
    Stroke_PY = suppressWarnings(as.numeric(Stroke_PY))
  ) %>%
  filter(
    is.finite(O_Stroke), O_Stroke %in% c(0L, 1L),
    is.finite(Stroke_PY), Stroke_PY > 0
  ) %>%
  mutate(
    log_Stroke_PY = log(Stroke_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_Stroke ~ Exposed + offset(log_Stroke_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_Stroke ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_Stroke_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("Stroke_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "Stroke_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "Stroke_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("Stroke_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()

## ---- 7) Forest plot B: Full adjusted model (all covariates), grouped by predictor ----
## ---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c(
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("Stroke_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()


################################################################################
################################################################################
################################################################################


################################ Modelling  ####################################
################################ Type2 #########################################
################################### CA  ########################################




library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA_Type2.csv")

data <- data %>%
  filter(!is.na(SEX), SEX != "I")
table(data$SEX)

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)


data <- data %>%
  mutate(
    # Convert date variables from YMD format
    D_CurSmoker   = ymd(BD_MEDI.CURRENT_SMOKER_FINAL27),
    D_ExSmoker    = ymd(BD_MEDI.EX_SMOKER_V226),
    D_NeverSmoker = ymd(BD_MEDI.NEVER_SMOKER28)
  ) %>%
  rowwise() %>%
  mutate(
    # Latest smoking-related date
    D_Smoking = {
      dates <- c(D_CurSmoker, D_ExSmoker, D_NeverSmoker)
      if (all(is.na(dates))) as.Date(NA) else max(dates, na.rm = TRUE)
    },
    
    # Smoking status based on most recent smoking record
    Smoker = case_when(
      !is.na(D_Smoking) & D_NeverSmoker == D_Smoking ~ 1,
      !is.na(D_Smoking) & D_ExSmoker == D_Smoking    ~ 2,
      !is.na(D_Smoking) & D_CurSmoker == D_Smoking   ~ 3,
      TRUE ~ NA_real_
    ),
    
    # If any smoking record is present, never-smoker is replaced by ex-smoker
    Smoker = if_else(
      Smoker == 1 & (!is.na(D_ExSmoker) | !is.na(D_CurSmoker)),
      2,
      Smoker
    ),
    
    # Recode with labels
    SmokingStatus = case_when(
      Smoker == 1 ~ "Never Smoked",
      Smoker == 2 ~ "Ex-Smoker",
      Smoker == 3 ~ "Current Smoker",
      is.na(Smoker) ~ "Missing"
    ),
    
    SmokingStatus = factor(
      SmokingStatus,
      levels = c(
        "Never Smoked",
        "Ex-Smoker",
        "Current Smoker",
        "Missing"
      )
    )
  ) %>%
  ungroup()

# Frequency table
table(data$SmokingStatus, useNA = "ifany")


parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}

#data <- data %>%
#  mutate(
#    type1_date = parse_any_date(EXPOSED_TYPE1DM_11_3_21_BIRM_CAM_DATE),
#    type2_date = parse_any_date(EXPOSED_TYPE2DIABETES_DATE),

#    type = case_when(
#      is.na(type1_date) & is.na(type2_date) ~ "Other",
#      !is.na(type1_date) &  is.na(type2_date) ~ "type1",
#      is.na(type1_date) & !is.na(type2_date) ~ "type2",

# Choose which type based on which date is EARLIER:
#      type1_date < type2_date ~ "type1",
#      type2_date < type1_date ~ "type2",
#      TRUE ~ "Other"
#    )
#  ) %>%
#  dplyr::select(-type1_date, -type2_date)



data <- subset(data, B_ATRIALFLUTTER_KOO == 0)  # keep only those at risk for incident CA
data <- subset(data, B_ATRIAL_FIBRILLATION == 0)  # keep only those at risk for incident CA


# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"

#data$SEX <- ifelse(is.na(data$SEX), "I", data$SEX)

data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")

data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

#data$type <- as.factor(data$type)
#data$type <- relevel(data$type, ref = "type1")

data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")

data$SmokingStatus <- as.factor(data$SmokingStatus)
data$SmokingStatus <- relevel(data$SmokingStatus, ref = "Never Smoked")

hist(data$Days_Diabetes_to_Index/365.25)
summary(data$Days_Diabetes_to_Index/365.25)

data$Diabetes_duration <- data$Days_Diabetes_to_Index/365.25


## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group","Diabetes_duration","SmokingStatus",
  "GFR","SEX","IMD","ETHNICITY",
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

## ---- 1) Clean data + create offset ----
##  CA_PY ,O_CA
df0 <- data %>%
  mutate(
    O_CA  = as.integer(O_CA),
    CA_PY = suppressWarnings(as.numeric(CA_PY))
  ) %>%
  filter(
    is.finite(O_CA), O_CA %in% c(0L, 1L),
    is.finite(CA_PY), CA_PY > 0
  ) %>%
  mutate(
    log_CA_PY = log(CA_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_CA ~ Exposed + offset(log_CA_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_CA ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_CA_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("CA_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "CA_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "CA_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("CA_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()


##    7---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c(
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","type","SmokingStatus","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("CA_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()


################################ Modelling  ####################################
################################ Type2 #########################################
################################# Mortality  ###################################




library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA_Type2.csv")

data <- data %>%
  filter(!is.na(SEX), SEX != "I")
table(data$SEX)

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)


data <- data %>%
  mutate(
    # Convert date variables from YMD format
    D_CurSmoker   = ymd(BD_MEDI.CURRENT_SMOKER_FINAL27),
    D_ExSmoker    = ymd(BD_MEDI.EX_SMOKER_V226),
    D_NeverSmoker = ymd(BD_MEDI.NEVER_SMOKER28)
  ) %>%
  rowwise() %>%
  mutate(
    # Latest smoking-related date
    D_Smoking = {
      dates <- c(D_CurSmoker, D_ExSmoker, D_NeverSmoker)
      if (all(is.na(dates))) as.Date(NA) else max(dates, na.rm = TRUE)
    },
    
    # Smoking status based on most recent smoking record
    Smoker = case_when(
      !is.na(D_Smoking) & D_NeverSmoker == D_Smoking ~ 1,
      !is.na(D_Smoking) & D_ExSmoker == D_Smoking    ~ 2,
      !is.na(D_Smoking) & D_CurSmoker == D_Smoking   ~ 3,
      TRUE ~ NA_real_
    ),
    
    # If any smoking record is present, never-smoker is replaced by ex-smoker
    Smoker = if_else(
      Smoker == 1 & (!is.na(D_ExSmoker) | !is.na(D_CurSmoker)),
      2,
      Smoker
    ),
    
    # Recode with labels
    SmokingStatus = case_when(
      Smoker == 1 ~ "Never Smoked",
      Smoker == 2 ~ "Ex-Smoker",
      Smoker == 3 ~ "Current Smoker",
      is.na(Smoker) ~ "Missing"
    ),
    
    SmokingStatus = factor(
      SmokingStatus,
      levels = c(
        "Never Smoked",
        "Ex-Smoker",
        "Current Smoker",
        "Missing"
      )
    )
  ) %>%
  ungroup()

# Frequency table
table(data$SmokingStatus, useNA = "ifany")



parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}



# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"


data$SEX <- factor(trimws(data$SEX), levels = c("M", "F"))
data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")

data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

#data$type <- as.factor(data$type)
#data$type <- relevel(data$type, ref = "type1")

data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")

data$SmokingStatus <- as.factor(data$SmokingStatus)
data$SmokingStatus <- relevel(data$SmokingStatus, ref = "Never Smoked")


hist(data$Days_Diabetes_to_Index/365.25)
summary(data$Days_Diabetes_to_Index/365.25)

data$Diabetes_duration <- data$Days_Diabetes_to_Index/365.25



## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group","Diabetes_duration","SmokingStatus",
  "GFR","SEX","IMD","ETHNICITY",
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

## ---- 1) Clean data + create offset ----
df0 <- data %>%
  mutate(
    O_Death  = as.integer(O_Death),
    Death_PY = suppressWarnings(as.numeric(Death_PY))
  ) %>%
  filter(
    is.finite(O_Death), O_Death %in% c(0L, 1L),
    is.finite(Death_PY), Death_PY > 0
  ) %>%
  mutate(
    log_Death_PY = log(Death_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_Death ~ Exposed + offset(log_Death_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_Death ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_Death_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("Death_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "Death_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "Death_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("Death_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()

## ---- 7) Forest plot B: Full adjusted model (all covariates), grouped by predictor ----

# Build a mapping: each coefficient -> which predictor (term label) it belongs to
#mm <- model.matrix(m_full$fit)
#assign_vec  <- attr(mm, "assign")
#term_labels <- attr(terms(m_full$fit), "term.labels")

#coef_map <- tibble::tibble(
#  term  = colnames(mm),
#  group = ifelse(assign_vec == 0, "(Intercept)", term_labels[assign_vec]),
#  ord   = seq_along(colnames(mm))  # preserves the model-matrix column order
#) %>%
#  dplyr::filter(term != "(Intercept)")

# Join mapping onto your IRR table and order by predictor (and within predictor)
#full_plot_df <- m_full$table %>%
# dplyr::filter(term != "(Intercept)") %>%
# dplyr::left_join(coef_map, by = "term") %>%
# order by predictor first, then the original coefficient order within predictor
#  dplyr::arrange(factor(group, levels = term_labels), ord) %>%
# set factor levels for plotting (reverse so first appears at top)
#  dplyr::mutate(term = factor(term, levels = rev(term)))

#p_full <- ggplot2::ggplot(full_plot_df, ggplot2::aes(x = IRR, y = term)) +
#  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
#  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
#  ggplot2::geom_point(size = 1.8) +
#  ggplot2::scale_x_log10() +
#  ggplot2::labs(
#    x = "IRR (log scale)",
#    y = NULL,
#    title = "Full adjusted model (Poisson + offset, robust SE)"
#  ) +
#  ggplot2::theme_bw(base_size = 11)

##########################
#p_full <- ggplot2::ggplot(full_plot_df, ggplot2::aes(x = IRR, y = term)) +
#  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
#  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
#  ggplot2::geom_point(size = 1.8) +
#  ggplot2::scale_x_log10() +
#  ggplot2::facet_grid(group ~ ., scales = "free_y", space = "free_y") +
#  ggplot2::labs(x = "IRR (log scale)", y = NULL,
#                title = "Full adjusted model (grouped by covariate)") +
#  ggplot2::theme_bw(base_size = 11)
#############################


## ---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c(
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","type","SmokingStatus","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("Death_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()

################################ Modelling  ####################################
################################ Type2 #########################################
################################# Dialysis  ####################################




library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA_Type2.csv")

data <- data %>%
  filter(!is.na(SEX), SEX != "I")

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)


data <- data %>%
  mutate(
    # Convert date variables from YMD format
    D_CurSmoker   = ymd(BD_MEDI.CURRENT_SMOKER_FINAL27),
    D_ExSmoker    = ymd(BD_MEDI.EX_SMOKER_V226),
    D_NeverSmoker = ymd(BD_MEDI.NEVER_SMOKER28)
  ) %>%
  rowwise() %>%
  mutate(
    # Latest smoking-related date
    D_Smoking = {
      dates <- c(D_CurSmoker, D_ExSmoker, D_NeverSmoker)
      if (all(is.na(dates))) as.Date(NA) else max(dates, na.rm = TRUE)
    },
    
    # Smoking status based on most recent smoking record
    Smoker = case_when(
      !is.na(D_Smoking) & D_NeverSmoker == D_Smoking ~ 1,
      !is.na(D_Smoking) & D_ExSmoker == D_Smoking    ~ 2,
      !is.na(D_Smoking) & D_CurSmoker == D_Smoking   ~ 3,
      TRUE ~ NA_real_
    ),
    
    # If any smoking record is present, never-smoker is replaced by ex-smoker
    Smoker = if_else(
      Smoker == 1 & (!is.na(D_ExSmoker) | !is.na(D_CurSmoker)),
      2,
      Smoker
    ),
    
    # Recode with labels
    SmokingStatus = case_when(
      Smoker == 1 ~ "Never Smoked",
      Smoker == 2 ~ "Ex-Smoker",
      Smoker == 3 ~ "Current Smoker",
      is.na(Smoker) ~ "Missing"
    ),
    
    SmokingStatus = factor(
      SmokingStatus,
      levels = c(
        "Never Smoked",
        "Ex-Smoker",
        "Current Smoker",
        "Missing"
      )
    )
  ) %>%
  ungroup()

# Frequency table
table(data$SmokingStatus, useNA = "ifany")



parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}


data <- subset(data, B_DIALYSIS_MM_BIRM_CAM == 0)  # keep only those at risk for incident DIALYSIS




# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"

data$SEX <- ifelse(is.na(data$SEX), "I", data$SEX)
data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")


data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

#data$type <- as.factor(data$type)
#data$type <- relevel(data$type, ref = "type1")

data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")

data$SmokingStatus <- as.factor(data$SmokingStatus)
data$SmokingStatus <- relevel(data$SmokingStatus, ref = "Never Smoked")

hist(data$Days_Diabetes_to_Index/365.25)
summary(data$Days_Diabetes_to_Index/365.25)

data$Diabetes_duration <- data$Days_Diabetes_to_Index/365.25



## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group","Diabetes_duration","SmokingStatus",
  "GFR","SEX","IMD","ETHNICITY",
  "Heart failure",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

## ---- 1) Clean data + create offset ----
###  Dialysis_PY,O_Dialysis

df0 <- data %>%
  mutate(
    O_Dialysis  = as.integer(O_Dialysis),
    Dialysis_PY = suppressWarnings(as.numeric(Dialysis_PY))
  ) %>%
  filter(
    is.finite(O_Dialysis), O_Dialysis %in% c(0L, 1L),
    is.finite(Dialysis_PY), Dialysis_PY > 0
  ) %>%
  mutate(
    log_Dialysis_PY = log(Dialysis_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_Dialysis ~ Exposed + offset(log_Dialysis_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_Dialysis ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_Dialysis_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("Dialysis_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "Dialysis_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "Dialysis_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("Dialysis_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()

## ---- 7) Forest plot B: Full adjusted model (all covariates), grouped by predictor ----
## ---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c(
  "Heart failure",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","type","SmokingStatus","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("Dialysis_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()


################################ Modelling  ####################################
################################ Type2 #########################################
################################# HF  ##########################################



library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA_Type2.csv")

data <- data %>%
  filter(!is.na(SEX), SEX != "I")

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)


data <- data %>%
  mutate(
    # Convert date variables from YMD format
    D_CurSmoker   = ymd(BD_MEDI.CURRENT_SMOKER_FINAL27),
    D_ExSmoker    = ymd(BD_MEDI.EX_SMOKER_V226),
    D_NeverSmoker = ymd(BD_MEDI.NEVER_SMOKER28)
  ) %>%
  rowwise() %>%
  mutate(
    # Latest smoking-related date
    D_Smoking = {
      dates <- c(D_CurSmoker, D_ExSmoker, D_NeverSmoker)
      if (all(is.na(dates))) as.Date(NA) else max(dates, na.rm = TRUE)
    },
    
    # Smoking status based on most recent smoking record
    Smoker = case_when(
      !is.na(D_Smoking) & D_NeverSmoker == D_Smoking ~ 1,
      !is.na(D_Smoking) & D_ExSmoker == D_Smoking    ~ 2,
      !is.na(D_Smoking) & D_CurSmoker == D_Smoking   ~ 3,
      TRUE ~ NA_real_
    ),
    
    # If any smoking record is present, never-smoker is replaced by ex-smoker
    Smoker = if_else(
      Smoker == 1 & (!is.na(D_ExSmoker) | !is.na(D_CurSmoker)),
      2,
      Smoker
    ),
    
    # Recode with labels
    SmokingStatus = case_when(
      Smoker == 1 ~ "Never Smoked",
      Smoker == 2 ~ "Ex-Smoker",
      Smoker == 3 ~ "Current Smoker",
      is.na(Smoker) ~ "Missing"
    ),
    
    SmokingStatus = factor(
      SmokingStatus,
      levels = c(
        "Never Smoked",
        "Ex-Smoker",
        "Current Smoker",
        "Missing"
      )
    )
  ) %>%
  ungroup()

# Frequency table
table(data$SmokingStatus, useNA = "ifany")



parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}




data <- subset(data, B_HF_BHAM_CAM_FINAL_V3 == 0)  # keep only those at risk for incident HF



# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"

data$SEX <- ifelse(is.na(data$SEX), "I", data$SEX)
data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")

data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

#data$type <- as.factor(data$type)
#data$type <- relevel(data$type, ref = "type1")

data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")

data$SmokingStatus <- as.factor(data$SmokingStatus)
data$SmokingStatus <- relevel(data$SmokingStatus, ref = "Never Smoked")

hist(data$Days_Diabetes_to_Index/365.25)
summary(data$Days_Diabetes_to_Index/365.25)

data$Diabetes_duration <- data$Days_Diabetes_to_Index/365.25




## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group","Diabetes_duration","SmokingStatus",
  "GFR","SEX","IMD","ETHNICITY",
  "Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

## ---- 1) Clean data + create offset ----
### HF_PY,O_HF
df0 <- data %>%
  mutate(
    O_HF  = as.integer(O_HF),
    HF_PY = suppressWarnings(as.numeric(HF_PY))
  ) %>%
  filter(
    is.finite(O_HF), O_HF %in% c(0L, 1L),
    is.finite(HF_PY), Death_PY > 0
  ) %>%
  mutate(
    log_HF_PY = log(HF_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_HF ~ Exposed + offset(log_HF_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_HF ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_HF_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("HF_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "HF_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "HF_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("HF_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()

## ---- 7) Forest plot B: Full adjusted model (all covariates), grouped by predictor ----
## ---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c("Dialysis",
                 "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
                 "Atrial flutter","Atrial fibrillation",
                 "Stroke unspecified","Haemorrhagic stroke",
                 "Transient ischaemic stroke"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","type","SmokingStatus","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("HF_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()


################################ Modelling  ####################################
################################ Type2 #########################################
#################################  IHD  ########################################




library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA_Type2.csv")

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)


data <- data %>%
  mutate(
    # Convert date variables from YMD format
    D_CurSmoker   = ymd(BD_MEDI.CURRENT_SMOKER_FINAL27),
    D_ExSmoker    = ymd(BD_MEDI.EX_SMOKER_V226),
    D_NeverSmoker = ymd(BD_MEDI.NEVER_SMOKER28)
  ) %>%
  rowwise() %>%
  mutate(
    # Latest smoking-related date
    D_Smoking = {
      dates <- c(D_CurSmoker, D_ExSmoker, D_NeverSmoker)
      if (all(is.na(dates))) as.Date(NA) else max(dates, na.rm = TRUE)
    },
    
    # Smoking status based on most recent smoking record
    Smoker = case_when(
      !is.na(D_Smoking) & D_NeverSmoker == D_Smoking ~ 1,
      !is.na(D_Smoking) & D_ExSmoker == D_Smoking    ~ 2,
      !is.na(D_Smoking) & D_CurSmoker == D_Smoking   ~ 3,
      TRUE ~ NA_real_
    ),
    
    # If any smoking record is present, never-smoker is replaced by ex-smoker
    Smoker = if_else(
      Smoker == 1 & (!is.na(D_ExSmoker) | !is.na(D_CurSmoker)),
      2,
      Smoker
    ),
    
    # Recode with labels
    SmokingStatus = case_when(
      Smoker == 1 ~ "Never Smoked",
      Smoker == 2 ~ "Ex-Smoker",
      Smoker == 3 ~ "Current Smoker",
      is.na(Smoker) ~ "Missing"
    ),
    
    SmokingStatus = factor(
      SmokingStatus,
      levels = c(
        "Never Smoked",
        "Ex-Smoker",
        "Current Smoker",
        "Missing"
      )
    )
  ) %>%
  ungroup()

# Frequency table
table(data$SmokingStatus, useNA = "ifany")



parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}




data <- subset(data, B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2 == 0)  # keep only those at risk for incident IHD
data <- subset(data, B_IHD_NOMI_BHAM_CAM == 0)  # keep only those at risk for incident IHD
data <- subset(data, B_MINFARCTION_BHAM_CAM == 0)  # keep only those at risk for incident IHD


# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"

data$SEX <- ifelse(is.na(data$SEX), "I", data$SEX)
data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")

data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

#data$type <- as.factor(data$type)
#data$type <- relevel(data$type, ref = "type1")

data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")

data$SmokingStatus <- as.factor(data$SmokingStatus)
data$SmokingStatus <- relevel(data$SmokingStatus, ref = "Never Smoked")

hist(data$Days_Diabetes_to_Index/365.25)
summary(data$Days_Diabetes_to_Index/365.25)

data$Diabetes_duration <- data$Days_Diabetes_to_Index/365.25



## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group","Diabetes_duration","SmokingStatus",
  "GFR","SEX","IMD","ETHNICITY",
  "Heart failure","Dialysis",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

## ---- 1) Clean data + create offset ----

###  IHD_PY ,O_IHD

df0 <- data %>%
  mutate(
    O_IHD  = as.integer(O_IHD),
    IHD_PY = suppressWarnings(as.numeric(IHD_PY))
  ) %>%
  filter(
    is.finite(O_IHD), O_IHD %in% c(0L, 1L),
    is.finite(IHD_PY), IHD_PY > 0
  ) %>%
  mutate(
    log_IHD_PY = log(IHD_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_IHD ~ Exposed + offset(log_IHD_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_IHD ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_IHD_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("IHD_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "IHD_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "IHD_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("IHD_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()

## ---- 7) Forest plot B: Full adjusted model (all covariates), grouped by predictor ----
## ---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c(
  "Heart failure","Dialysis",
  "Atrial flutter","Atrial fibrillation",
  "Stroke unspecified","Haemorrhagic stroke",
  "Transient ischaemic stroke"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","type","SmokingStatus","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("IHD_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()


################################ Modelling  ####################################
################################ Type2 #########################################
################################# Stroke  ######################################





library(dplyr)
library(ggplot2)
library(writexl)
library(sandwich)
library(lmtest)
library(MASS)
library(tidyr)
library(forcats)
library(lubridate)

setwd("")

data <- read.csv("data_DKA_Type2.csv")

data <- data %>%
  filter(!is.na(SEX), SEX != "I")

data$Age_Group <- cut(
  data$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(data$Age_Group)


data <- data %>%
  mutate(
    # Convert date variables from YMD format
    D_CurSmoker   = ymd(BD_MEDI.CURRENT_SMOKER_FINAL27),
    D_ExSmoker    = ymd(BD_MEDI.EX_SMOKER_V226),
    D_NeverSmoker = ymd(BD_MEDI.NEVER_SMOKER28)
  ) %>%
  rowwise() %>%
  mutate(
    # Latest smoking-related date
    D_Smoking = {
      dates <- c(D_CurSmoker, D_ExSmoker, D_NeverSmoker)
      if (all(is.na(dates))) as.Date(NA) else max(dates, na.rm = TRUE)
    },
    
    # Smoking status based on most recent smoking record
    Smoker = case_when(
      !is.na(D_Smoking) & D_NeverSmoker == D_Smoking ~ 1,
      !is.na(D_Smoking) & D_ExSmoker == D_Smoking    ~ 2,
      !is.na(D_Smoking) & D_CurSmoker == D_Smoking   ~ 3,
      TRUE ~ NA_real_
    ),
    
    # If any smoking record is present, never-smoker is replaced by ex-smoker
    Smoker = if_else(
      Smoker == 1 & (!is.na(D_ExSmoker) | !is.na(D_CurSmoker)),
      2,
      Smoker
    ),
    
    # Recode with labels
    SmokingStatus = case_when(
      Smoker == 1 ~ "Never Smoked",
      Smoker == 2 ~ "Ex-Smoker",
      Smoker == 3 ~ "Current Smoker",
      is.na(Smoker) ~ "Missing"
    ),
    
    SmokingStatus = factor(
      SmokingStatus,
      levels = c(
        "Never Smoked",
        "Ex-Smoker",
        "Current Smoker",
        "Missing"
      )
    )
  ) %>%
  ungroup()

# Frequency table
table(data$SmokingStatus, useNA = "ifany")




parse_any_date <- function(x) {
  # keep if already a Date / POSIX
  if (inherits(x, "Date"))  return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  
  # Excel numeric dates
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  
  # character/factor -> character, treat "" as NA, parse multiple orders
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  suppressWarnings(
    as.Date(parse_date_time(
      x,
      orders = c("dmy", "ymd", "mdy", "dmy HMS", "ymd HMS", "mdy HMS"),
      exact = FALSE
    ))
  )
}



data <- subset(data, B_STROKEUNSPECIFIED_BHAM_CAM_V2 == 0)  # keep only those at risk for incident Stroke
data <- subset(data, B_STROKE_HAEMRGIC_BHAM_CAM_V2 == 0)  # keep only those at risk for incident Stroke
data <- subset(data, B_TRANSIENT_ISCHAEMIC_ATTACK_TIA == 0)  # keep only those at risk for incident Stroke



# multiple renames
data$Indexegfrcat_label[data$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
data$Indexegfrcat_label[data$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
data$Indexegfrcat_label[data$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
data$Indexegfrcat_label[data$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(data)[names(data) == "Indexegfrcat_label"]<- "GFR"

names(data)[names(data) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(data)[names(data) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(data)[names(data) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD_With_MI"
names(data)[names(data) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD_Without_MI"
names(data)[names(data) == "B_MINFARCTION_BHAM_CAM"]<- "Myocardial infarction"
names(data)[names(data) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(data)[names(data) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(data)[names(data) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Stroke unspecified"
names(data)[names(data) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(data)[names(data) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic stroke"

data$SEX <- ifelse(is.na(data$SEX), "I", data$SEX)
data$SEX <- as.factor(data$SEX)
data$SEX <- relevel(data$SEX, ref = "M")


data$Age_group <- as.factor(data$Age_Group)
data$Age_group <- relevel(data$Age_group, ref = "[0,18]")

data$ETHNICITY <- as.factor(data$ETHNICITY)
data$ETHNICITY <- relevel(data$ETHNICITY, ref = "WHITE")

#data$type <- as.factor(data$type)
#data$type <- relevel(data$type, ref = "type1")


data$GFR <- as.factor(data$GFR)
data$GFR <- relevel(data$GFR, ref = ">90")

data$SmokingStatus <- as.factor(data$SmokingStatus)
data$SmokingStatus <- relevel(data$SmokingStatus, ref = "Never Smoked")

hist(data$Days_Diabetes_to_Index/365.25)
summary(data$Days_Diabetes_to_Index/365.25)

data$Diabetes_duration <- data$Days_Diabetes_to_Index/365.25



## =========================
## Poisson rate models with robust SE + forest plots
## =========================

## ---- 0) Define RHS terms (your full model) ----
rhs_terms <- c(
  "Exposed","Age_Group","Diabetes_duration","SmokingStatus",
  "GFR","SEX","IMD","ETHNICITY",
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation"
)

## ---- 1) Clean data + create offset ----
### Stroke_PY ,O_Stroke

df0 <- data %>%
  mutate(
    O_Stroke  = as.integer(O_Stroke),
    Stroke_PY = suppressWarnings(as.numeric(Stroke_PY))
  ) %>%
  filter(
    is.finite(O_Stroke), O_Stroke %in% c(0L, 1L),
    is.finite(Stroke_PY), Stroke_PY > 0
  ) %>%
  mutate(
    log_Stroke_PY = log(Stroke_PY)
  )

## Make key covariates factors + make missing explicit (prevents NA/Inf in X from NAs)
factor_vars <- intersect(
  c("Exposed","GFR","SEX","IMD","ETHNICITY","Age_Group"),
  names(df0)
)

df0 <- df0 %>%
  mutate(across(all_of(factor_vars),
                ~ fct_explicit_na(as.factor(.x), na_level = "MISSING"))) %>%
  droplevels()

## ---- 2) Utility: fit Poisson + robust SE and return IRR table ----
fit_pois_robust <- function(formula, data, model_label) {
  fit <- glm(formula, family = poisson(link = "log"), data = data)
  
  V_HC0 <- sandwich::vcovHC(fit, type = "HC0")
  b  <- coef(fit)
  se <- sqrt(diag(V_HC0))
  
  out <- data.frame(
    model = model_label,
    term = names(b),
    estimate = b,
    robust_se = se,
    IRR = exp(b),
    LCL = exp(b - 1.96 * se),
    UCL = exp(b + 1.96 * se),
    p.value = 2 * pnorm(-abs(b / se)),
    row.names = NULL
  )
  
  list(fit = fit, V = V_HC0, table = out)
}

## ---- 3) Build formulas ----


# Exposed-only model
form_exposed <- as.formula("O_Stroke ~ Exposed + offset(log_Stroke_PY)")

# Wrap terms in backticks if they are not syntactic names
rhs_terms_bt <- ifelse(make.names(rhs_terms) != rhs_terms,
                       paste0("`", rhs_terms, "`"),
                       rhs_terms)

form_full <- as.formula(
  paste("O_Stroke ~", paste(rhs_terms_bt, collapse = " + "), "+ offset(log_Stroke_PY)")
)


## ---- 4) Fit models ----
m_exposed <- fit_pois_robust(form_exposed, df0, model_label = "Exposed only")
m_full    <- fit_pois_robust(form_full,    df0, model_label = "Full adjusted")

## Optional: print robust coefficient tests
cat("\n--- Exposed only: robust coeftest ---\n")
print(lmtest::coeftest(m_exposed$fit, vcov. = m_exposed$V))

cat("\n--- Full adjusted: robust coeftest ---\n")
print(lmtest::coeftest(m_full$fit, vcov. = m_full$V))

## ---- 5) Save IRR tables ----
dir.create("Stroke_Model", showWarnings = FALSE, recursive = TRUE)

write.csv(m_exposed$table, "Stroke_Model/Poisson_ExposedOnly_IRR_robust.csv", row.names = FALSE)
write.csv(m_full$table,    "Stroke_Model/Poisson_Full_IRR_robust.csv",       row.names = FALSE)

## ---- 6) Forest plot A: Exposed effect (crude vs adjusted) ----
get_exposed_row <- function(tbl) {
  # If Exposed is a factor, coefficient will usually be "Exposed1" (or similar)
  # If Exposed is numeric, coefficient will be "Exposed"
  # This grabs any row starting with "Exposed" but not the intercept
  tbl %>%
    filter(term != "(Intercept)") %>%
    filter(grepl("^Exposed", term))
}

exposed_comp <- bind_rows(
  get_exposed_row(m_exposed$table),
  get_exposed_row(m_full$table)
) %>%
  mutate(model = factor(model, levels = c("Exposed only", "Full adjusted")))

p_exposed <- ggplot(exposed_comp, aes(x = IRR, y = model)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.2) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    x = "IRR for Exposed (log scale)",
    y = NULL,
    title = "Exposed effect: crude vs adjusted (Poisson + offset, robust SE)"
  ) +
  theme_bw(base_size = 11)

tiff("Stroke_Model/Forest_Exposed_Crude_vs_Adjusted.tiff",
     width = 9, height = 4, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_exposed)
dev.off()

## ---- 7) Forest plot B: Full adjusted model (all covariates), grouped by predictor ----
## ---- Add reference rows (IRR=1) for multi-level categorical vars only ----

fit <- m_full$fit
mf  <- model.frame(fit)

# Which RHS variables are factors AND have >2 levels (exclude binary)
rhs_clean <- gsub("`", "", rhs_terms)
fac_vars  <- intersect(rhs_clean, names(mf))
fac_vars  <- fac_vars[sapply(mf[fac_vars], is.factor)]
fac_vars  <- fac_vars[sapply(mf[fac_vars], function(x) nlevels(x) > 2)]  # <-- skip binary

# Coefficient order from the model (to keep within-variable order stable)
coef_order <- tibble::tibble(
  term = names(coef(fit)),
  ord  = seq_along(coef(fit))
) %>%
  dplyr::filter(term != "(Intercept)")

# Group each coefficient to a RHS variable (prefix match)
get_group <- function(term_chr) {
  tc <- gsub("`", "", term_chr)
  hit <- which(startsWith(tc, rhs_clean))
  if (length(hit) > 0) rhs_clean[hit[1]] else "OTHER"
}

coef_df <- m_full$table %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::left_join(coef_order, by = "term") %>%
  dplyr::mutate(
    group = vapply(term, get_group, character(1)),
    # label: remove backticks just for plotting
    term_plot = gsub("`", "", term)
  )

# Create reference rows (one per multi-level factor)
ref_df <- dplyr::bind_rows(lapply(fac_vars, function(v) {
  ref_level <- levels(mf[[v]])[1]  # reference is the first level (unless you relevelled)
  tibble::tibble(
    model = coef_df$model[1],
    term  = paste0("REF__", v),            # internal unique id
    estimate = 0,
    robust_se = NA_real_,
    IRR = 1, LCL = 1, UCL = 1,
    p.value = NA_real_,
    ord = 0,                                # put reference first within group
    group = v,
    term_plot = paste0(v, ": ", ref_level, " (ref)")
  )
}))

# Combine + order by variable, then within variable (ref first, then coefficients)
plot_df <- dplyr::bind_rows(ref_df, coef_df) %>%
  dplyr::mutate(group = factor(group, levels = c(rhs_clean, "OTHER"))) %>%
  dplyr::arrange(group, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))


# Binary variables for which you DON'T want a facet-strip label
hide_groups <- c(
  "Heart failure","Dialysis",
  "IHD_With_MI","IHD_Without_MI","Myocardial infarction",
  "Atrial flutter","Atrial fibrillation"
)

plot_df <- plot_df %>%
  dplyr::mutate(
    group_clean = gsub("`", "", as.character(group)),
    # blank strip label for selected binary vars
    group_facet = dplyr::if_else(group_clean %in% hide_groups, "", group_clean),
    group_facet = factor(
      group_facet,
      levels = c("Exposed","Age_Group","GFR","SEX","IMD","ETHNICITY","type","SmokingStatus","", "OTHER")
    )
  ) %>%
  dplyr::arrange(group_facet, ord) %>%
  dplyr::mutate(term_plot = factor(term_plot, levels = rev(unique(term_plot))))

p_full <- ggplot2::ggplot(plot_df, ggplot2::aes(x = IRR, y = term_plot)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = LCL, xmax = UCL), height = 0.2) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_x_log10() +
  ggplot2::facet_grid(
    group_facet ~ .,
    scales = "free_y", space = "free_y",
    labeller = ggplot2::labeller(group_facet = ggplot2::label_wrap_gen(width = 12))
  ) +
  ggplot2::labs(x = "IRR (log scale)", y = NULL,
                title = "Full adjusted model (with reference categories)") +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, size = 8,
                                         margin = ggplot2::margin(t=2,b=2,l=6,r=6)),
    panel.spacing.y = grid::unit(0.25, "lines")
  )


tiff("Stroke_Model/Forest_Full_Model_AllCovariates.tiff",
     width = 11, height = 8, units = "in", res = 300,
     compression = "lzw", type = "cairo")
print(p_full)
dev.off()

################################################################################
################################################################################


