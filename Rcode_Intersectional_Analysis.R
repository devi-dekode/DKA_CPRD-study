



install.packages("emmeans", repos = "https://cloud.r-project.org")
install.packages("broom", repos = "https://cloud.r-project.org")

## ---- packages ----
library(dplyr)
library(ggplot2)
library(forcats)
library(broom)
#install.packages("emmeans")
library(emmeans)
library(lubridate)

setwd("")

df<-read.csv("data_DKA.csv")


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

df2 <- df %>%
  mutate(
    type1_date = parse_any_date(EXPOSED_TYPE1DM_11_3_21_BIRM_CAM_DATE),
    type2_date = parse_any_date(EXPOSED_TYPE2DIABETES_DATE),
    
    type = case_when(
      is.na(type1_date) & is.na(type2_date) ~ NA_character_,
      !is.na(type1_date) &  is.na(type2_date) ~ "type1",
      is.na(type1_date) & !is.na(type2_date) ~ "type2",
      
      # Choose which type based on which date is EARLIER:
      type1_date < type2_date ~ "type1",
      type2_date < type1_date ~ "type2",
      
      TRUE ~ "tie"
    )
  ) %>%
  select(-type1_date, -type2_date)

dim(df2)
head(df2)

#############################################################################

df<-df2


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


vars_to_keep <- c("patid", "REGION", "SEX","ETHNICITY","O_Death","Age_Group","Exposed","IMD")  # include exposed if you want it kept

df_keep <- df[df$Exposed == 1, vars_to_keep, drop = FALSE]
names(df_keep)
dim(df_keep)

write.csv(df_keep, file="Intersectional_Analyses_DKA11.csv")



dat_clean <- df_keep %>%
  mutate(across(everything(), ~{
    x <- trimws(as.character(.x))
    x[tolower(x) %in% c("missing","MISSING", "na", "")] <- NA
    x
  })) %>%
  filter(complete.cases(.))

df<-dat_clean
dim(df)
head(df)

##1) Clean variables + make an intersectional group

library(dplyr)

df <- df %>%
  mutate(
    REGION    = trimws(REGION),
    SEX       = toupper(trimws(SEX)),
    ETHNICITY = toupper(trimws(ETHNICITY)),
    Age_Group = trimws(Age_Group),
    IMD=trimws(IMD),
    O_Death = as.integer(O_Death)
  )

df <- df %>% mutate(Age_Group = factor(Age_Group, levels = c("[0,18]", "(18,65]", "65+")))

## 2A) Descriptive intersectional table (REGION × SEX × ETHNICITY X IMD), stratified by Age_group

tab_int_age <- df %>%
  group_by(REGION, SEX, ETHNICITY,IMD, Age_Group) %>%
  summarise(
    n = n(),
    deaths = sum(O_Death == 1, na.rm = TRUE),
    risk = deaths / n,
    .groups = "drop"
  ) %>%
  arrange(desc(risk), desc(n))

tab_int_age


## 2B) Descriptive table for the FULL intersection (REGION × SEX × ETHNICITY x IMD × Age_group)

tab_full <- df %>%
  mutate(int4 = interaction(REGION, SEX, ETHNICITY,IMD, Age_Group, drop = TRUE, sep = " | ")) %>%
  group_by(int4) %>%
  summarise(
    n = n(),
    deaths = sum(O_Death == 1, na.rm = TRUE),
    risk = deaths / n,
    .groups = "drop"
  ) %>%
  arrange(desc(risk), desc(n))

dim(tab_full)
names(tab_full)


write.csv(tab_full, file="Intersectional_DKA11.csv",row.names = FALSE)

data<-df

## ---- 1) clean + make factors (prevents glm dropping rows due to NA) ----
data2 <- data %>%
  mutate(
    O_Death = as.integer(O_Death),
    
    REGION    = fct_explicit_na(factor(REGION),    na_level = "missing"),
    SEX       = fct_explicit_na(factor(SEX),       na_level = "missing"),
    ETHNICITY = fct_explicit_na(factor(ETHNICITY), na_level = "missing"),
    Age_Group = fct_explicit_na(factor(Age_Group), na_level = "missing"),
    IMD       = fct_explicit_na(factor(IMD),       na_level = "missing"),
    
    # core intersection (commonly used)
    sex_eth = interaction(SEX, ETHNICITY, sep = ":", drop = TRUE),
    
    # full 5-way intersection (can be high-dimensional; use for descriptive/top-N plots)
    inter5 = interaction(REGION, SEX, ETHNICITY, Age_Group, IMD, sep = " | ", drop = TRUE)
  )

## ---- 2) DESCRIPTIVE: observed death rates by intersection ----
min_n <- 10  # change to 1/5/20 depending on your dataset size

obs <- data2 %>%
  group_by(REGION, Age_Group, IMD, SEX, ETHNICITY) %>%
  summarise(
    n = n(),
    deaths = sum(O_Death, na.rm = TRUE),
    rate = deaths / n,
    .groups = "drop"
  ) %>%
  mutate(sex_eth = interaction(SEX, ETHNICITY, sep=":"))

#########################################################################################
## ---- Plot A: observed death rate by SEX:ETHNICITY, faceted by Age_group and IMD ----
##########################################################################################

library(dplyr)
library(ggplot2)
library(scales)

p_obs <- obs %>%
  filter(n >= min_n) %>%
  ggplot(aes(x = sex_eth, y = rate)) +
  geom_col(width = 0.8) +
  coord_flip() +
  facet_grid(Age_Group ~ IMD) +
  scale_y_continuous(
    labels = label_percent(accuracy = 1),
    breaks = breaks_width(0.25),   # fewer ticks: 0%,25%,50%,75%,100%
    limits = c(0, 1)
  ) +
  labs(
    x = "Intersection (SEX:ETHNICITY)",
    y = "Observed death rate",
    title = "Observed death rate by intersection (SEX × ETHNICITY), stratified by Age_group and IMD"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title   = element_text(size = 14, face = "bold"),
    axis.title.x = element_text(size = 12, margin = margin(t = 10)),
    axis.title.y = element_text(size = 12, margin = margin(r = 10)),
    axis.text.x  = element_text(size = 10),
    axis.text.y  = element_text(size = 9),
    strip.text   = element_text(size = 11),
    plot.margin  = margin(10, 10, 10, 10)
  )

p_obs


tiff(
  filename = "Intersectional_Analyses/updated/p1.tiff",
  width = 12, height = 8, units = "in",  # <- bigger canvas
  res = 300,
  compression = "lzw",
  type = "cairo"
)
print(p_obs)
dev.off()
###############################################################################
###############################################################################

## ---- Plot B: observed death rate by REGION and intersection (optional) ----

library(dplyr)
library(ggplot2)
library(scales)

p_obs_region <- obs %>%
  filter(n >= min_n) %>%
  ggplot(aes(x = sex_eth, y = rate)) +
  geom_col(width = 0.8) +
  coord_flip() +
  facet_grid(REGION ~ Age_Group) +
  scale_y_continuous(
    labels = label_percent(accuracy = 1),
    breaks = breaks_width(0.25),  # fewer ticks
    limits = c(0, 1)
  ) +
  labs(
    x = "Intersection (SEX:ETHNICITY)",
    y = "Observed death rate",
    title = "Observed death rate by REGION and intersection (SEX × ETHNICITY)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title   = element_text(size = 14, face = "bold"),
    axis.title.x = element_text(size = 12, margin = margin(t = 10)),
    axis.title.y = element_text(size = 12, margin = margin(r = 10)),
    axis.text.x  = element_text(size = 10),
    axis.text.y  = element_text(size = 9),
    strip.text   = element_text(size = 11),
    plot.margin  = margin(10, 10, 10, 10)
  )

p_obs_region

tiff(
  filename = "Intersectional_Analyses/updated/p2.tiff",
  width = 12, height = 10, units = "in",  # <- bigger than before
  res = 300,
  compression = "lzw",
  type = "cairo"
)
print(p_obs_region)
dev.off()




###############################################################################
###############################################################################


## ---- 3) MODEL: intersectional (SEX * ETHNICITY) + other variables ----
fit <- glm(
  O_Death ~ REGION + Age_Group + IMD + SEX * ETHNICITY,
  data = data2,
  family = binomial()
)

## ---- Plot C: forest plot of adjusted odds ratios (ORs) ----
or_tbl <- tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
  filter(term != "(Intercept)") %>%
  mutate(term = gsub("`", "", term))

library(ggplot2)
library(scales)

p_or <- ggplot(
  or_tbl,
  aes(
    x = reorder(term, estimate),
    y = estimate,
    ymin = conf.low,
    ymax = conf.high
  )
) +
  geom_pointrange(size = 0.4) +
  geom_hline(yintercept = 1, linetype = 2) +
  coord_flip() +
  scale_y_log10(  # <- ORs usually read best on log scale
    breaks = c(0.25, 0.5, 1, 2, 4, 8),
    labels = label_number()
  ) +
  labs(
    x = NULL,
    y = "Adjusted odds ratio (95% CI)",
    title = "Adjusted associations with death_event (logistic regression)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title   = element_text(size = 14, face = "bold"),
    axis.title.y = element_text(size = 12, margin = margin(r = 10)),
    axis.title.x = element_text(size = 12, margin = margin(t = 10)),
    axis.text.x  = element_text(size = 10),
    axis.text.y  = element_text(size = 9),
    plot.margin  = margin(10, 30, 10, 10)  # extra right margin for long labels
  )

p_or

tiff(
  filename = "Intersectional_Analyses/updated/p3.tiff",
  width = 10, height = 8, units = "in",
  res = 300,
  compression = "lzw",
  type = "cairo"
)
print(p_or)
dev.off()


################################################################################
################################################################################


## ---- 4) MODEL-BASED (adjusted) intersectional probabilities ----
# Adjusted predicted Pr(death_event) for SEX × ETHNICITY within each Age_group and IMD
emm <- emmeans(fit, ~ SEX * ETHNICITY | Age_Group + IMD, type = "response") %>%
  as.data.frame() %>%
  mutate(sex_eth = interaction(SEX, ETHNICITY, sep=":"))

library(ggplot2)
library(scales)

p_adj <- ggplot(emm, aes(x = sex_eth, y = prob, ymin = asymp.LCL, ymax = asymp.UCL)) +
  geom_pointrange(size = 0.4) +
  coord_flip() +
  facet_grid(Age_Group ~ IMD) +
  scale_y_continuous(
    labels = label_percent(accuracy = 1),
    breaks = breaks_width(0.25),  # fewer ticks
    limits = c(0, 1)
  ) +
  labs(
    x = "Intersection (SEX:ETHNICITY)",
    y = "Adjusted Pr(death_event)",
    title = "Adjusted risk by intersection (SEX × ETHNICITY), stratified by Age_group and IMD"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title   = element_text(size = 14, face = "bold"),
    axis.title.x = element_text(size = 12, margin = margin(t = 10)),
    axis.title.y = element_text(size = 12, margin = margin(r = 10)),
    axis.text.x  = element_text(size = 10),
    axis.text.y  = element_text(size = 9),
    strip.text   = element_text(size = 11),
    plot.margin  = margin(10, 10, 10, 10)
  )

p_adj

tiff(
  filename = "Intersectional_Analyses/updated/p4.tiff",
  width = 12, height = 8, units = "in",
  res = 300,
  compression = "lzw",
  type = "cairo"
)
print(p_adj)
dev.off()







#################  FINAL PLOT ####################
################################################################################
################################################################################


## ---- 5) OPTIONAL: full 5-way intersection (REGION|SEX|ETHNICITY|Age_group|IMD) top-N plot ----
inter_sum <- data2 %>%
  group_by(inter5) %>%
  summarise(
    n = n(),
    deaths = sum(O_Death, na.rm = TRUE),
    rate = deaths / n,
    .groups = "drop"
  ) %>%
  filter(n >= min_n) %>%
  arrange(desc(rate))

write.csv(inter_sum, file="Top_20_comm_atleast_10members.csv")

library(dplyr)
library(ggplot2)
library(scales)
library(stringr)

p_inter_top <- inter_sum %>%
  slice_max(rate, n = 20) %>%
  mutate(inter5_wrapped = str_wrap(as.character(inter5), width = 35)) %>%  # wrap long labels
  ggplot(aes(x = reorder(inter5_wrapped, rate), y = rate)) +
  geom_col(width = 0.8) +
  coord_flip() +
  scale_y_continuous(
    labels = label_percent(accuracy = 1),
    breaks = breaks_width(0.25),
    limits = c(0, 1)
  ) +
  labs(
    x = NULL,
    y = "Observed death rate",
    title = "Top 20 intersectional strata by observed death rate (min_n applied)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title   = element_text(size = 14, face = "bold"),
    axis.title.y = element_text(size = 12, margin = margin(r = 10)),
    axis.title.x = element_text(size = 12, margin = margin(t = 10)),
    axis.text.x  = element_text(size = 10),
    axis.text.y  = element_text(size = 9),
    plot.margin  = margin(10, 10, 10, 10)
  )

p_inter_top

tiff(
  filename = "Intersectional_Analyses/updated/p5.tiff",
  width = 12, height = 8, units = "in",
  res = 300,
  compression = "lzw",
  type = "cairo"
)
print(p_inter_top)
dev.off()



#########################################################
##################### TOP 20 PLOT #######################
#########################################################

total_deaths <- sum(inter_sum$deaths, na.rm = TRUE)
total_n      <- sum(inter_sum$n, na.rm = TRUE)

library(dplyr)

inter_sum_results <- inter_sum %>%
  mutate(
    rate = deaths / n
  ) %>%
  rowwise() %>%
  mutate(
    ci_low  = binom.test(deaths, n)$conf.int[1],
    ci_high = binom.test(deaths, n)$conf.int[2]
  ) %>%
  ungroup() %>%
  mutate(
    rate_percent = round(rate * 100, 2),
    ci_low_percent = round(ci_low * 100, 2),
    ci_high_percent = round(ci_high * 100, 2),
    ci_numeric = paste0(
      rate_percent, "% (95% CI: ",
      ci_low_percent, " to ",
      ci_high_percent, "%)"
    )
  )

inter_sum_results %>%
  select(inter5, n, deaths, rate_percent, ci_low_percent, ci_high_percent, ci_numeric)
#write.csv(inter_sum_results, file="inter_sum_results.csv")

##################################################

# ============================================================
#  Plot top 20 with confidence intervals and p-values
# ============================================================

library(dplyr)
library(ggplot2)
library(scales)
library(stringr)

# ============================================================
#  Add CI and p-values to inter_sum
# ============================================================

total_deaths <- sum(inter_sum$deaths, na.rm = TRUE)
total_n      <- sum(inter_sum$n, na.rm = TRUE)

inter_sum_results <- inter_sum %>%
  mutate(
    rate = deaths / n,
    non_deaths = n - deaths
  ) %>%
  rowwise() %>%
  mutate(
    # Exact 95% CI for observed death proportion
    ci_low  = binom.test(deaths, n)$conf.int[1],
    ci_high = binom.test(deaths, n)$conf.int[2],
    
    # p-value comparing this stratum with the rest of the sample
    p_value = prop.test(
      x = c(deaths, total_deaths - deaths),
      n = c(n, total_n - n),
      correct = FALSE
    )$p.value
  ) %>%
  ungroup() %>%
  mutate(
    p_label = case_when(
      p_value < 0.001 ~ "p<0.001",
      TRUE ~ paste0("p=", sprintf("%.3f", p_value))
    )
  )

# ============================================================
#  Plot top 20 with CI and p-values
# ============================================================

p_inter_top <- inter_sum_results %>%
  slice_max(rate, n = 20) %>%
  mutate(
    inter5_wrapped = str_wrap(as.character(inter5), width = 35),
    
    label_text = paste0(
      round(rate * 100, 1), "% ",
      "(95% CI: ",
      round(ci_low * 100, 1), "–",
      round(ci_high * 100, 1), "%; ",
      p_label, ")"
    )
  ) %>%
  ggplot(aes(x = reorder(inter5_wrapped, rate), y = rate)) +
  geom_col(width = 0.75, fill = "grey55") +
  geom_errorbar(
    aes(ymin = ci_low, ymax = ci_high),
    width = 0.18,
    linewidth = 0.7
  ) +
  geom_text(
    aes(
      y = ci_high + 0.04,
      label = label_text
    ),
    hjust = 0,
    size = 3.1
  ) +
  coord_flip(clip = "off") +
  scale_y_continuous(
    labels = label_percent(accuracy = 1),
    breaks = seq(0, 1.75, 0.25),
    limits = c(0, 1.80),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = NULL,
    y = "Observed death proportion with 95% CI",
    #title = "Top 20 intersectional strata by observed death proportion",
    # subtitle = "P-values compare each stratum with the rest of the sample",
    title = "",
    subtitle = ""
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 10),
    axis.title.x = element_text(size = 12, margin = margin(t = 10)),
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 9),
    panel.grid.major.y = element_blank(),
    plot.margin = margin(10, 10, 10, 10)
  )

p_inter_top


####################
tiff(
  filename = "Top_20_plot1.tiff",
  width = 11, height = 8, units = "in",
  res = 300,
  compression = "lzw",
  type = "cairo"
)
print(p_inter_top)
dev.off()

#########################################################
########################################################














###############################################################################
############################# without Age_Group ###############################
################################################################################


data <- df

library(dplyr)
library(forcats)
library(ggplot2)
library(scales)
library(broom)
library(emmeans)
library(stringr)

## make sure output folder exists
dir.create("Intersectional_Analyses/updated", showWarnings = FALSE, recursive = TRUE)

## ---- 1) clean + make factors (NO Age_Group) ----
data2 <- data %>%
  mutate(
    # safer if O_Death might be factor/character:
    O_Death = as.integer(as.character(O_Death)),
    
    REGION    = fct_explicit_na(factor(REGION),    na_level = "missing"),
    SEX       = fct_explicit_na(factor(SEX),       na_level = "missing"),
    ETHNICITY = fct_explicit_na(factor(ETHNICITY), na_level = "missing"),
    IMD       = fct_explicit_na(factor(IMD),       na_level = "missing"),
    
    # core intersection
    sex_eth = interaction(SEX, ETHNICITY, sep = ":", drop = TRUE),
    
    # full intersection WITHOUT age group (now 4-way)
    inter4 = interaction(REGION, SEX, ETHNICITY, IMD, sep = " | ", drop = TRUE)
  )

## ---- 2) DESCRIPTIVE: observed death rates by intersection (NO Age_Group) ----
min_n <- 10

obs <- data2 %>%
  group_by(REGION, IMD, SEX, ETHNICITY) %>%
  summarise(
    n = n(),
    deaths = sum(O_Death, na.rm = TRUE),
    rate = deaths / n,
    .groups = "drop"
  ) %>%
  mutate(sex_eth = interaction(SEX, ETHNICITY, sep=":"))

#########################################################################################
## ---- Plot A: observed death rate by SEX:ETHNICITY, faceted by IMD ----
#########################################################################################

p_obs <- obs %>%
  filter(n >= min_n) %>%
  ggplot(aes(x = sex_eth, y = rate)) +
  geom_col(width = 0.8) +
  coord_flip() +
  facet_wrap(~ IMD) +
  scale_y_continuous(
    labels = label_percent(accuracy = 1),
    breaks = breaks_width(0.25),
    limits = c(0, 1)
  ) +
  labs(
    x = "Intersection (SEX:ETHNICITY)",
    y = "Observed death rate",
    title = "Observed death rate by intersection (SEX × ETHNICITY), stratified by IMD"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title   = element_text(size = 14, face = "bold"),
    axis.title.x = element_text(size = 12, margin = margin(t = 10)),
    axis.title.y = element_text(size = 12, margin = margin(r = 10)),
    axis.text.x  = element_text(size = 10),
    axis.text.y  = element_text(size = 9),
    strip.text   = element_text(size = 11),
    plot.margin  = margin(10, 10, 10, 10)
  )

p_obs

tiff(
  filename = "Intersectional_Analyses/updated/p1_withoutAge.tiff",
  width = 12, height = 8, units = "in",
  res = 300, compression = "lzw", type = "cairo"
)
print(p_obs)
dev.off()

#########################################################################################
## ---- Plot B: observed death rate by REGION and intersection, faceted by IMD ----
#########################################################################################

p_obs_region <- obs %>%
  filter(n >= min_n) %>%
  ggplot(aes(x = sex_eth, y = rate)) +
  geom_col(width = 0.8) +
  coord_flip() +
  facet_grid(REGION ~ IMD) +
  scale_y_continuous(
    labels = label_percent(accuracy = 1),
    breaks = breaks_width(0.25),
    limits = c(0, 1)
  ) +
  labs(
    x = "Intersection (SEX:ETHNICITY)",
    y = "Observed death rate",
    title = "Observed death rate by REGION and intersection (SEX × ETHNICITY), stratified by IMD"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title   = element_text(size = 14, face = "bold"),
    axis.title.x = element_text(size = 12, margin = margin(t = 10)),
    axis.title.y = element_text(size = 12, margin = margin(r = 10)),
    axis.text.x  = element_text(size = 10),
    axis.text.y  = element_text(size = 9),
    strip.text   = element_text(size = 11),
    plot.margin  = margin(10, 10, 10, 10)
  )

p_obs_region

tiff(
  filename = "Intersectional_Analyses/updated/p2_withoutAge.tiff",
  width = 12, height = 10, units = "in",
  res = 300, compression = "lzw", type = "cairo"
)
print(p_obs_region)
dev.off()

###############################################################################
## ---- 3) MODEL: intersectional (SEX * ETHNICITY) + other variables (NO Age_Group) ----
###############################################################################

fit <- glm(
  O_Death ~ REGION + IMD + SEX * ETHNICITY,
  data = data2,
  family = binomial()
)

## ---- Plot C: forest plot of adjusted odds ratios (ORs) ----
or_tbl <- tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
  filter(term != "(Intercept)") %>%
  mutate(term = gsub("`", "", term))

p_or <- ggplot(
  or_tbl,
  aes(
    x = reorder(term, estimate),
    y = estimate,
    ymin = conf.low,
    ymax = conf.high
  )
) +
  geom_pointrange(size = 0.4) +
  geom_hline(yintercept = 1, linetype = 2) +
  coord_flip() +
  scale_y_log10(
    breaks = c(0.25, 0.5, 1, 2, 4, 8),
    labels = label_number()
  ) +
  labs(
    x = NULL,
    y = "Adjusted odds ratio (95% CI)",
    title = "Adjusted associations with O_Death (logistic regression)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title   = element_text(size = 14, face = "bold"),
    axis.title.y = element_text(size = 12, margin = margin(r = 10)),
    axis.title.x = element_text(size = 12, margin = margin(t = 10)),
    axis.text.x  = element_text(size = 10),
    axis.text.y  = element_text(size = 9),
    plot.margin  = margin(10, 30, 10, 10)
  )

p_or

tiff(
  filename = "Intersectional_Analyses/updated/p3_withoutAge.tiff",
  width = 10, height = 8, units = "in",
  res = 300, compression = "lzw", type = "cairo"
)
print(p_or)
dev.off()



###############################################################################
## ---- 4) MODEL-BASED (adjusted) probabilities (NO Age_Group) ----
###############################################################################




emm <- emmeans(fit, ~ SEX * ETHNICITY | IMD, type = "response") %>%
  as.data.frame() %>%
  mutate(sex_eth = interaction(SEX, ETHNICITY, sep=":"))

p_adj <- ggplot(emm, aes(x = sex_eth, y = prob, ymin = asymp.LCL, ymax = asymp.UCL)) +
  geom_pointrange(size = 0.4) +
  coord_flip() +
  facet_wrap(~ IMD) +
  scale_y_continuous(
    labels = label_percent(accuracy = 1),
    breaks = breaks_width(0.25),
    limits = c(0, 1)
  ) +
  labs(
    x = "Intersection (SEX:ETHNICITY)",
    y = "Adjusted Pr(O_Death)",
    title = "Adjusted risk by intersection (SEX × ETHNICITY), stratified by IMD"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title   = element_text(size = 14, face = "bold"),
    axis.title.x = element_text(size = 12, margin = margin(t = 10)),
    axis.title.y = element_text(size = 12, margin = margin(r = 10)),
    axis.text.x  = element_text(size = 10),
    axis.text.y  = element_text(size = 9),
    strip.text   = element_text(size = 11),
    plot.margin  = margin(10, 10, 10, 10)
  )

p_adj

tiff(
  filename = "p4_withoutAge.tiff",
  width = 12, height = 8, units = "in",
  res = 300, compression = "lzw", type = "cairo"
)
print(p_adj)
dev.off()

###  another code.

emm <- emmeans(fit, ~ SEX * ETHNICITY | IMD, type = "response") %>%
  as.data.frame() %>%
  mutate(sex_eth = interaction(SEX, ETHNICITY, sep = ":"))

p_adj <- ggplot(emm, aes(x = sex_eth, y = prob, ymin = asymp.LCL, ymax = asymp.UCL)) +
  geom_errorbar(width = 0.2, colour = "red", linewidth = 0.5) +   # CI line
  geom_point(colour = "blue", size = 2.5) +                        # estimate
  coord_flip() +
  facet_wrap(~ IMD) +
  scale_y_continuous(
    labels = label_percent(accuracy = 1),
    breaks = breaks_width(0.25),
    limits = c(0, 1)
  ) +
  labs(
    x = "Intersection (SEX:ETHNICITY)",
    y = "Adjusted Pr(O_Death)",
    title = ""
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title   = element_text(size = 14, face = "bold"),
    axis.title.x = element_text(size = 12, margin = margin(t = 10)),
    axis.title.y = element_text(size = 12, margin = margin(r = 10)),
    axis.text.x  = element_text(size = 10),
    axis.text.y  = element_text(size = 9),
    strip.text   = element_text(size = 11),
    plot.margin  = margin(10, 10, 10, 10)
  )

p_adj

tiff(
  filename = "p4_withoutAge-21.tiff",
  width = 12, height = 8, units = "in",
  res = 300, compression = "lzw", type = "cairo"
)
print(p_adj)
dev.off()




###############################################################################
## ---- 5) OPTIONAL: full intersection top-N (now REGION|SEX|ETHNICITY|IMD) ----
###############################################################################

## new work on 22/04/26

inter_sum <- data2 %>%
  group_by(inter4) %>%
  summarise(
    n = n(),
    deaths = sum(O_Death, na.rm = TRUE),
    rate = deaths / n,
    .groups = "drop"
  ) %>%
  filter(n >= min_n) %>%
  arrange(desc(rate))

p_inter_top <- inter_sum %>%
  slice_max(rate, n = 20) %>%
  mutate(inter4_wrapped = str_wrap(as.character(inter4), width = 35)) %>%
  ggplot(aes(x = reorder(inter4_wrapped, rate), y = rate)) +
  geom_col(width = 0.8) +
  coord_flip() +
  scale_y_continuous(
    labels = label_percent(accuracy = 1),
    breaks = breaks_width(0.25),
    limits = c(0, 1)
  ) +
  labs(
    x = NULL,
    y = "Observed death rate",
    title = "Top 20 intersectional strata by observed death rate (min_n applied)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title   = element_text(size = 14, face = "bold"),
    axis.title.y = element_text(size = 12, margin = margin(r = 10)),
    axis.title.x = element_text(size = 12, margin = margin(t = 10)),
    axis.text.x  = element_text(size = 10),
    axis.text.y  = element_text(size = 9),
    plot.margin  = margin(10, 10, 10, 10)
  )

p_inter_top

tiff(
  filename = "p5_withoutAge.tiff",
  width = 12, height = 8, units = "in",
  res = 300, compression = "lzw", type = "cairo"
)
print(p_inter_top)
dev.off()

############################## The end #########################################