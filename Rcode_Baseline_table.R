

################################################################################
##################### Baseline Table for full cohort ###########################
################################################################################

setwd("")
# Load packages
library(dplyr)
#install.packages("tableone")
library(tableone)

# Read dataset
df <- read.csv("data_DKA.csv")

df$REGION <- ifelse(
  df$REGION %in% c("Yorkshire & The Humber", "Yorkshire and The Humber"),
  "Yorkshire and The Humber",
  df$REGION
)

df$Age_Group <- cut(
  df$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(df$Age_Group)



############################ Smoking variable together ##############
library(dplyr)
library(lubridate)

df <- df %>%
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
table(df$COV_SmokingStatus, useNA = "ifany")
############################################################


# multiple renames
df$Indexegfrcat_label[df$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
df$Indexegfrcat_label[df$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
df$Indexegfrcat_label[df$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
df$Indexegfrcat_label[df$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
df$Indexegfrcat_label[df$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(df)[names(df) == "Indexegfrcat_label"]<- "GFR"



names(df)[names(df) == "B.M.EX_SMOKER_V2.26"]<- "Ex smoker"
names(df)[names(df) == "B.M.CURRENT_SMOKER_FINAL.27"]<- "Current smoker"
names(df)[names(df) == "B.M.NONSMOKER.25"]<- "Non smoker"
names(df)[names(df) == "B.M.NEVER_SMOKER.28"]<- "Never smoker"

names(df)[names(df) == "B_PVD_BHAM_CAM_V3"]<- "Peripheral vascular disease"
names(df)[names(df) == "B_VTENOPE_V2_BIRM_CAM"]<- "Venous thromboembolism"
names(df)[names(df) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD including MI"
names(df)[names(df) == "B_MINFARCTION_BHAM_CAM"]<- "MI"
names(df)[names(df) == "B_INTERVENTIONAORTICANEURYSM"]<- "Aortic aneyrusm"
names(df)[names(df) == "B_VALVULARDISEASES_BHAM_CAM_V2"]<- "Valvular disease"
names(df)[names(df) == "B_PRESSURE_ULCER"]<- "Pressure ulcer"
names(df)[names(df) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(df)[names(df) == "B_CARDIOMYOPATHY_BHAM_CAM"]<- "Cardiomyopathy"
names(df)[names(df) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(df)[names(df) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic attack"
names(df)[names(df) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD not including MI"
names(df)[names(df) == "B_PULM_OEDEMA"]<- "Pumonary oedema"
names(df)[names(df) == "B_PULMONARY_EMBOLISM_PEV2_BIRM_CAM"]<- "Pulmonary embolism"
names(df)[names(df) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(df)[names(df) == "B_ISCHAEMICSTROKE_BHAM_CAM_V2"]<- "Ischaemic stroke"
names(df)[names(df) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Unspecified stroke"
names(df)[names(df) == "B_RHABDOMYOLYSIS"]<- "Rhabdomyolisis"
names(df)[names(df) == "B_GASTROINTESTINALHAEMORRHAGE"]<- "Gastrointestinal haemorrhage"
names(df)[names(df) == "B_RESUSCITATION"]<- "Resuscitation"
names(df)[names(df) == "B_SEIZURES_TLC_V2"]<- "Seizures"
names(df)[names(df) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(df)[names(df) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(df)[names(df) == "B_CONFUSION"]<- "Confusion"
names(df)[names(df) == "B_ICU_ADMISSION"]<- "ITU admission"




# Select variables of interest
vars <- c("Days_Diabetes_to_Index","Age_EpiIndex","IHD_PY",		"CA_PY",	"Stroke_PY",	"HF_PY",	"Dialysis_PY",	"Death_PY","REGION","ETHNICITY","SEX","Age_Group","GFR","bmi_cat","IMD","type","COV_SmokingStatus","Ex smoker", "Current smoker", "Non smoker", "Never smoker", "Peripheral vascular disease", "Venous thromboembolism", 
          "IHD including MI", "MI", "Aortic aneyrusm","Valvular disease", "Pressure ulcer", "Heart failure",
          "Cardiomyopathy", "Dialysis", "Transient ischaemic attack", "IHD not including MI", "Pumonary oedema",
          "Pulmonary embolism", "Atrial flutter", "Ischaemic stroke", "Unspecified stroke",  "Rhabdomyolisis",
          "Gastrointestinal haemorrhage","Resuscitation", "Seizures", "Haemorrhagic stroke", "Atrial fibrillation",
          "Confusion", "ITU admission")

#df_subset <- df[, vars]

library(dplyr)

df_subset <- df %>%
  select(Exposed, all_of(vars))

df_subset$Exposed <- factor(df_subset$Exposed,
                            levels = c(0, 1),
                            labels = c("Unexposed", "Exposed"))
library(tableone)

categorical_vars <- c("REGION","ETHNICITY","SEX","Age_Group","GFR","bmi_cat","IMD","type","COV_SmokingStatus","Ex smoker", "Current smoker", "Non smoker", "Never smoker", "Peripheral vascular disease", "Venous thromboembolism", 
                      "IHD including MI", "MI", "Aortic aneyrusm","Valvular disease", "Pressure ulcer", "Heart failure",
                      "Cardiomyopathy", "Dialysis", "Transient ischaemic attack", "IHD not including MI", "Pumonary oedema",
                      "Pulmonary embolism", "Atrial flutter", "Ischaemic stroke", "Unspecified stroke",  "Rhabdomyolisis",
                      "Gastrointestinal haemorrhage","Resuscitation", "Seizures", "Haemorrhagic stroke", "Atrial fibrillation",
                      "Confusion", "ITU admission")



continuous_vars <- c(
  "Days_Diabetes_to_Index",
  "Age_EpiIndex",
  "IHD_PY",
  "CA_PY",
  "Stroke_PY",
  "HF_PY",
  "Dialysis_PY",
  "Death_PY"
)

table1 <- CreateTableOne(
  vars = vars,
  strata = "Exposed",
  data = df_subset,
  factorVars = categorical_vars,
  test = TRUE
)

table1_output <- print(
  table1,
  showAllLevels = TRUE,
  test = TRUE,
  pDigits = 3,
  nonnormal = continuous_vars,
  printToggle = FALSE,
  noSpaces = TRUE
)


write.csv(table1_output, "Baseline_DKA.csv")


################################################################################
##################### Baseline Table for Type1 #################################
################################################################################


setwd("")
# Load packages
library(dplyr)
#install.packages("tableone")
library(tableone)

# Read dataset
df <- read.csv("data_DKA.csv")

df_type1 <- df %>%
  filter(type == "type1")

dim(df_type1)

df <-df_type1

df$REGION <- ifelse(
  df$REGION %in% c("Yorkshire & The Humber", "Yorkshire and The Humber"),
  "Yorkshire and The Humber",
  df$REGION
)

df$Age_Group <- cut(
  df$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(df$Age_Group)

############################ Smoking variable together ##############
library(dplyr)
library(lubridate)

df <- df %>%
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
table(df$COV_SmokingStatus, useNA = "ifany")


# multiple renames
df$Indexegfrcat_label[df$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
df$Indexegfrcat_label[df$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
df$Indexegfrcat_label[df$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
df$Indexegfrcat_label[df$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
df$Indexegfrcat_label[df$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(df)[names(df) == "Indexegfrcat_label"]<- "GFR"


names(df)[names(df) == "B.M.EX_SMOKER_V2.26"]<- "Ex smoker"
names(df)[names(df) == "B.M.CURRENT_SMOKER_FINAL.27"]<- "Current smoker"
names(df)[names(df) == "B.M.NONSMOKER.25"]<- "Non smoker"
names(df)[names(df) == "B.M.NEVER_SMOKER.28"]<- "Never smoker"
names(df)[names(df) == "B_PVD_BHAM_CAM_V3"]<- "Peripheral vascular disease"
names(df)[names(df) == "B_VTENOPE_V2_BIRM_CAM"]<- "Venous thromboembolism"
names(df)[names(df) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD including MI"
names(df)[names(df) == "B_MINFARCTION_BHAM_CAM"]<- "MI"
names(df)[names(df) == "B_INTERVENTIONAORTICANEURYSM"]<- "Aortic aneyrusm"
names(df)[names(df) == "B_VALVULARDISEASES_BHAM_CAM_V2"]<- "Valvular disease"
names(df)[names(df) == "B_PRESSURE_ULCER"]<- "Pressure ulcer"
names(df)[names(df) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(df)[names(df) == "B_CARDIOMYOPATHY_BHAM_CAM"]<- "Cardiomyopathy"
names(df)[names(df) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(df)[names(df) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic attack"
names(df)[names(df) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD not including MI"
names(df)[names(df) == "B_PULM_OEDEMA"]<- "Pumonary oedema"
names(df)[names(df) == "B_PULMONARY_EMBOLISM_PEV2_BIRM_CAM"]<- "Pulmonary embolism"
names(df)[names(df) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(df)[names(df) == "B_ISCHAEMICSTROKE_BHAM_CAM_V2"]<- "Ischaemic stroke"
names(df)[names(df) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Unspecified stroke"
names(df)[names(df) == "B_RHABDOMYOLYSIS"]<- "Rhabdomyolisis"
names(df)[names(df) == "B_GASTROINTESTINALHAEMORRHAGE"]<- "Gastrointestinal haemorrhage"
names(df)[names(df) == "B_RESUSCITATION"]<- "Resuscitation"
names(df)[names(df) == "B_SEIZURES_TLC_V2"]<- "Seizures"
names(df)[names(df) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(df)[names(df) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(df)[names(df) == "B_CONFUSION"]<- "Confusion"
names(df)[names(df) == "B_ICU_ADMISSION"]<- "ITU admission"


# Select variables of interest
vars <- c("REGION","ETHNICITY","SEX","Age_Group","GFR","bmi_cat","IMD","COV_SmokingStatus","Ex smoker", "Current smoker", "Non smoker", "Never smoker", "Peripheral vascular disease", "Venous thromboembolism", 
          "IHD including MI", "MI", "Aortic aneyrusm","Valvular disease", "Pressure ulcer", "Heart failure",
          "Cardiomyopathy", "Dialysis", "Transient ischaemic attack", "IHD not including MI", "Pumonary oedema",
          "Pulmonary embolism", "Atrial flutter", "Ischaemic stroke", "Unspecified stroke",  "Rhabdomyolisis",
          "Gastrointestinal haemorrhage","Resuscitation", "Seizures", "Haemorrhagic stroke", "Atrial fibrillation",
          "Confusion", "ITU admission")

#df_subset <- df[, vars]

library(dplyr)

df_subset <- df %>%
  select(Exposed, all_of(vars))

df_subset$Exposed <- factor(df_subset$Exposed,
                            levels = c(0, 1),
                            labels = c("Unexposed", "Exposed"))
library(tableone)

categorical_vars <- c("REGION","ETHNICITY","SEX","Age_Group","GFR","bmi_cat","IMD","COV_SmokingStatus","Ex smoker", "Current smoker", "Non smoker", "Never smoker", "Peripheral vascular disease", "Venous thromboembolism", 
                      "IHD including MI", "MI", "Aortic aneyrusm","Valvular disease", "Pressure ulcer", "Heart failure",
                      "Cardiomyopathy", "Dialysis", "Transient ischaemic attack", "IHD not including MI", "Pumonary oedema",
                      "Pulmonary embolism", "Atrial flutter", "Ischaemic stroke", "Unspecified stroke",  "Rhabdomyolisis",
                      "Gastrointestinal haemorrhage","Resuscitation", "Seizures", "Haemorrhagic stroke", "Atrial fibrillation",
                      "Confusion", "ITU admission")

table1 <- CreateTableOne(
  vars = vars,
  strata = "Exposed",
  data = df_subset,
  factorVars = categorical_vars,
  test = TRUE
)

print(table1,
      showAllLevels = TRUE,
      test = TRUE,
      pDigits = 3)

write.csv(print(table1, showAllLevels = TRUE), "Type1/Baseline_DKA_Type1.csv")

################################################################################
##################### Baseline Table for Type2 #################################
################################################################################

setwd("")
# Load packages
library(dplyr)
#install.packages("tableone")
library(tableone)

# Read dataset
df <- read.csv("data_DKA.csv")

df_type2 <- df %>%
  filter(type == "type2")

dim(df_type2)

df <-df_type2

df$REGION <- ifelse(
  df$REGION %in% c("Yorkshire & The Humber", "Yorkshire and The Humber"),
  "Yorkshire and The Humber",
  df$REGION
)

df$Age_Group <- cut(
  df$Age_EpiIndex,
  breaks = c(0, 18, 65, Inf),
  right = FALSE,
  include.lowest = TRUE,
  labels = c(
    "[0,18]",
    "(18,65]",
    "65+"
  )
)

table(df$Age_Group)

############################ Smoking variable together ##############
library(dplyr)
library(lubridate)

df <- df %>%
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
table(df$COV_SmokingStatus, useNA = "ifany")


# multiple renames
df$Indexegfrcat_label[df$Indexegfrcat_label == ">90 (Stage 1)"] <- ">90"
df$Indexegfrcat_label[df$Indexegfrcat_label == "60-90 (Stage 2)"] <- "60-90"
df$Indexegfrcat_label[df$Indexegfrcat_label == "30-59 (Stage 3)"] <- "30-59"
df$Indexegfrcat_label[df$Indexegfrcat_label == "<30 (Stage 4)"] <- "<30"
df$Indexegfrcat_label[df$Indexegfrcat_label == "missing or implausible values"] <- "missing"
names(df)[names(df) == "Indexegfrcat_label"]<- "GFR"


names(df)[names(df) == "B.M.EX_SMOKER_V2.26"]<- "Ex smoker"
names(df)[names(df) == "B.M.CURRENT_SMOKER_FINAL.27"]<- "Current smoker"
names(df)[names(df) == "B.M.NONSMOKER.25"]<- "Non smoker"
names(df)[names(df) == "B.M.NEVER_SMOKER.28"]<- "Never smoker"
names(df)[names(df) == "B_PVD_BHAM_CAM_V3"]<- "Peripheral vascular disease"
names(df)[names(df) == "B_VTENOPE_V2_BIRM_CAM"]<- "Venous thromboembolism"
names(df)[names(df) == "B_IHDINCLUDINGMI_BHAM_CAM_OPTIMALV2"]<- "IHD including MI"
names(df)[names(df) == "B_MINFARCTION_BHAM_CAM"]<- "MI"
names(df)[names(df) == "B_INTERVENTIONAORTICANEURYSM"]<- "Aortic aneyrusm"
names(df)[names(df) == "B_VALVULARDISEASES_BHAM_CAM_V2"]<- "Valvular disease"
names(df)[names(df) == "B_PRESSURE_ULCER"]<- "Pressure ulcer"
names(df)[names(df) == "B_HF_BHAM_CAM_FINAL_V3"]<- "Heart failure"
names(df)[names(df) == "B_CARDIOMYOPATHY_BHAM_CAM"]<- "Cardiomyopathy"
names(df)[names(df) == "B_DIALYSIS_MM_BIRM_CAM"]<- "Dialysis"
names(df)[names(df) == "B_TRANSIENT_ISCHAEMIC_ATTACK_TIA"]<- "Transient ischaemic attack"
names(df)[names(df) == "B_IHD_NOMI_BHAM_CAM"]<- "IHD not including MI"
names(df)[names(df) == "B_PULM_OEDEMA"]<- "Pumonary oedema"
names(df)[names(df) == "B_PULMONARY_EMBOLISM_PEV2_BIRM_CAM"]<- "Pulmonary embolism"
names(df)[names(df) == "B_ATRIALFLUTTER_KOO"]<- "Atrial flutter"
names(df)[names(df) == "B_ISCHAEMICSTROKE_BHAM_CAM_V2"]<- "Ischaemic stroke"
names(df)[names(df) == "B_STROKEUNSPECIFIED_BHAM_CAM_V2"]<- "Unspecified stroke"
names(df)[names(df) == "B_RHABDOMYOLYSIS"]<- "Rhabdomyolisis"
names(df)[names(df) == "B_GASTROINTESTINALHAEMORRHAGE"]<- "Gastrointestinal haemorrhage"
names(df)[names(df) == "B_RESUSCITATION"]<- "Resuscitation"
names(df)[names(df) == "B_SEIZURES_TLC_V2"]<- "Seizures"
names(df)[names(df) == "B_STROKE_HAEMRGIC_BHAM_CAM_V2"]<- "Haemorrhagic stroke"
names(df)[names(df) == "B_ATRIAL_FIBRILLATION"]<- "Atrial fibrillation"
names(df)[names(df) == "B_CONFUSION"]<- "Confusion"
names(df)[names(df) == "B_ICU_ADMISSION"]<- "ITU admission"


# Select variables of interest
vars <- c("REGION","ETHNICITY","SEX","Age_Group","GFR","bmi_cat","IMD","COV_SmokingStatus","Ex smoker", "Current smoker", "Non smoker", "Never smoker", "Peripheral vascular disease", "Venous thromboembolism", 
          "IHD including MI", "MI", "Aortic aneyrusm","Valvular disease", "Pressure ulcer", "Heart failure",
          "Cardiomyopathy", "Dialysis", "Transient ischaemic attack", "IHD not including MI", "Pumonary oedema",
          "Pulmonary embolism", "Atrial flutter", "Ischaemic stroke", "Unspecified stroke",  "Rhabdomyolisis",
          "Gastrointestinal haemorrhage","Resuscitation", "Seizures", "Haemorrhagic stroke", "Atrial fibrillation",
          "Confusion", "ITU admission")

#df_subset <- df[, vars]

library(dplyr)

df_subset <- df %>%
  select(Exposed, all_of(vars))

df_subset$Exposed <- factor(df_subset$Exposed,
                            levels = c(0, 1),
                            labels = c("Unexposed", "Exposed"))
library(tableone)

categorical_vars <- c("REGION","ETHNICITY","SEX","Age_Group","GFR","bmi_cat","IMD","COV_SmokingStatus","Ex smoker", "Current smoker", "Non smoker", "Never smoker", "Peripheral vascular disease", "Venous thromboembolism", 
                      "IHD including MI", "MI", "Aortic aneyrusm","Valvular disease", "Pressure ulcer", "Heart failure",
                      "Cardiomyopathy", "Dialysis", "Transient ischaemic attack", "IHD not including MI", "Pumonary oedema",
                      "Pulmonary embolism", "Atrial flutter", "Ischaemic stroke", "Unspecified stroke",  "Rhabdomyolisis",
                      "Gastrointestinal haemorrhage","Resuscitation", "Seizures", "Haemorrhagic stroke", "Atrial fibrillation",
                      "Confusion", "ITU admission")

table1 <- CreateTableOne(
  vars = vars,
  strata = "Exposed",
  data = df_subset,
  factorVars = categorical_vars,
  test = TRUE
)

print(table1,
      showAllLevels = TRUE,
      test = TRUE,
      pDigits = 3)


write.csv(print(table1, showAllLevels = TRUE), "Type2/Baseline_DKA_Type2.csv")

########################### The end ############################################

