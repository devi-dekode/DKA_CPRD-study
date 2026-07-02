
####################################  
####  R code for incidence rate ####
####################################


########################################################################################
##########################################  Full data ##################################
########################################################################################


setwd("")

df<-read.csv("DKA_Full_Cohort.csv")
names(df)
length(unique(df$patid))

library(dplyr)
library(lubridate)
library(tidyr)

df %>%
  mutate(year = year(as.Date(INDEX_DATE))) %>%
  group_by(patid, year) %>%
  summarise(n = n(), .groups = "drop")
#df

df %>%
  mutate(year = lubridate::year(as.Date(INDEX_DATE))) %>%
  distinct(patid, year)

annual_count <- df %>%
  mutate(year = year(as.Date(INDEX_DATE))) %>%
  count(year, name = "annual_count")
annual_count


far_future <- as.Date("2999-12-31")

person_years <- df %>%
  mutate(
    epistart        = as.Date(INDEX_DATE),
    death_date      = as.Date(DEATH_DATE),
    transfer_date   = as.Date(TRANSFER_DATE),
    collection_date = as.Date(COLLECTION_DATE),
    
    # earliest of death, transfer, collection
    overall_exit = pmin(
      coalesce(death_date, far_future),
      coalesce(transfer_date, far_future),
      coalesce(collection_date, far_future)
    )
  ) %>%
  # keep valid follow-up only
  filter(!is.na(epistart), overall_exit >= epistart) %>%
  
  # create all calendar years from epistart year to exit year
  rowwise() %>%
  mutate(year = list(seq(year(epistart), year(overall_exit)))) %>%
  unnest(year) %>%
  ungroup() %>%
  
  # define annual start and annual exit
  mutate(
    year_start  = as.Date(paste0(year, "-01-01")),
    year_end    = as.Date(paste0(year, "-12-31")),
    
    annual_start = pmax(epistart, year_start),
    annual_exit  = pmin(overall_exit, year_end),
    
    # your formula exactly
    person_year = as.numeric(annual_exit - annual_start) / 365.25
  ) %>%
  
  # keep non-negative person-time
  filter(person_year >= 0) %>%
  select(patid, year, epistart, overall_exit, annual_start, annual_exit, person_year)

##person_years

###################


annual_py <- person_years %>%
  group_by(year) %>%
  summarise(total_person_years = sum(person_year, na.rm = TRUE), .groups = "drop")

annual_py



write.csv(person_years, file="person_years.csv")
write.csv(annual_py, file="annual_py.csv")


df <- read.csv("DKA_DATA_HES.csv")
names(df)
length(unique(df$patid))

library(dplyr)
library(lubridate)

df <- df %>%
  mutate(
    epistart_date = as.Date(epistart),
    year = year(epistart_date)
  ) %>%
  filter(year >= 2001 & year <= 2023)

length(unique(df$patid))

# Keep recurrent events
# Remove this distinct() line if you want to keep every row exactly as recorded
df_recurrent <- df %>%
  distinct(patid, epistart_date, .keep_all = TRUE)

dim(df_recurrent)

# Count number of episodes for each patient in each year
episodes_per_patient_year <- df_recurrent %>%
  count(patid, year, name = "n_episodes")

# Count total number of DKA episodes in each year
cases_per_year <- df_recurrent %>%
  count(year, name = "cases")

# Optional: yearly summary with both episodes and unique patients
yearly_summary <- df_recurrent %>%
  group_by(year) %>%
  summarise(
    total_episodes = n(),
    unique_patients = n_distinct(patid),
    .groups = "drop"
  )

#episodes_per_patient_year
cases_per_year
yearly_summary

cases_per_year <- df_recurrent %>%
  distinct(patid, year) %>%
  count(year, name = "cases")
cases_per_year

write.csv(cases_per_year, file="cases_per_year_1.csv")

cases_per_year <- df_recurrent %>%
  count(year, name = "cases")
cases_per_year
write.csv(cases_per_year, file="cases_per_year.csv")



capabilities("cairo")
library(ggplot2)
library(dplyr)


incidence_data <- cases_per_year %>%
  left_join(annual_py, by = "year") %>%
  filter(year >= 2001 & year <= 2022) %>%
  mutate(
    incidence_rate = cases / total_person_years * 100000
  )



p1<-ggplot(incidence_data, aes(x = year, y = incidence_rate)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_x_continuous(
    breaks = 2001:2022,
    limits = c(2001, 2022)
  ) +
  labs(
    x = "Year",
    y = "Incidence rate per 100,000 person-years",
    title = ""
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

tiff(
  filename = "DKA_incidence_rate_2001_2022.tiff",
  width = 9,
  height = 5,
  units = "in",
  res = 300,
  compression = "lzw",
  type = "cairo"
)

print(p1)

dev.off()



# Optional: save incidence data
write.csv(incidence_data, file = "incidence_rate_2001_2022.csv", row.names = FALSE)


########################################################################################
###############################  type1 #################################################
########################################################################################


setwd("")

df<-read.csv("DKA_Full_Cohort.csv")
names(df)
length(unique(df$patid))

dataset_type1 <- df[
  !is.na(df$EXPOSED_TYPE1DM_11_3_21_BIRM_CAM_DATE) &
    df$EXPOSED_TYPE1DM_11_3_21_BIRM_CAM_DATE != "",
]

df<-dataset_type1 
dim(df)

library(dplyr)
library(lubridate)
library(tidyr)

df %>%
  mutate(year = year(as.Date(INDEX_DATE))) %>%
  group_by(patid, year) %>%
  summarise(n = n(), .groups = "drop")
#df

df %>%
  mutate(year = lubridate::year(as.Date(INDEX_DATE))) %>%
  distinct(patid, year)

annual_count <- df %>%
  mutate(year = year(as.Date(INDEX_DATE))) %>%
  count(year, name = "annual_count")
annual_count


# Replace these with your real column names
# patient_id, epistart, death_date, transfer_date, collection_date

far_future <- as.Date("2999-12-31")

person_years <- df %>%
  mutate(
    epistart        = as.Date(INDEX_DATE),
    death_date      = as.Date(DEATH_DATE),
    transfer_date   = as.Date(TRANSFER_DATE),
    collection_date = as.Date(COLLECTION_DATE),
    
    # earliest of death, transfer, collection
    overall_exit = pmin(
      coalesce(death_date, far_future),
      coalesce(transfer_date, far_future),
      coalesce(collection_date, far_future)
    )
  ) %>%
  # keep valid follow-up only
  filter(!is.na(epistart), overall_exit >= epistart) %>%
  
  # create all calendar years from epistart year to exit year
  rowwise() %>%
  mutate(year = list(seq(year(epistart), year(overall_exit)))) %>%
  unnest(year) %>%
  ungroup() %>%
  
  # define annual start and annual exit
  mutate(
    year_start  = as.Date(paste0(year, "-01-01")),
    year_end    = as.Date(paste0(year, "-12-31")),
    
    annual_start = pmax(epistart, year_start),
    annual_exit  = pmin(overall_exit, year_end),
    
    # your formula exactly
    person_year = as.numeric(annual_exit - annual_start) / 365.25
  ) %>%
  
  # keep non-negative person-time
  filter(person_year >= 0) %>%
  select(patid, year, epistart, overall_exit, annual_start, annual_exit, person_year)

##person_years

###################


annual_py <- person_years %>%
  group_by(year) %>%
  summarise(total_person_years = sum(person_year, na.rm = TRUE), .groups = "drop")

annual_py



#write.csv(person_years, file="person_years.csv")
write.csv(annual_py, file="annual_py_type1.csv")




#########################################  Cases ###############################



df1<-read.csv("data_DKA.csv")

patid_type1_exposed <- df1[
  df1$Exposed == 1 & df1$type == "type1",
  "patid",
  drop = FALSE
]
# Remove duplicate patid
patid_type1_exposed <- unique(patid_type1_exposed)

############################

df <- read.csv("DKA_DATA_HES.csv")
names(df)
dim(df)
length(unique(df$patid))

merged_data <- merge(
  patid_type1_exposed,
  df,
  by = "patid"
)


# Check merged data
dim(merged_data)
length(unique(merged_data$patid))
df<-merged_data



library(dplyr)
library(lubridate)

df <- df %>%
  mutate(
    epistart_date = as.Date(epistart),
    year = year(epistart_date)
  ) %>%
  filter(year >= 2001 & year <= 2023)

length(unique(df$patid))

# Keep recurrent events
# Remove this distinct() line if you want to keep every row exactly as recorded
df_recurrent <- df %>%
  distinct(patid, epistart_date, .keep_all = TRUE)

dim(df_recurrent)

# Count number of episodes for each patient in each year
episodes_per_patient_year <- df_recurrent %>%
  count(patid, year, name = "n_episodes")

# Count total number of DKA episodes in each year
cases_per_year <- df_recurrent %>%
  count(year, name = "cases")

# Optional: yearly summary with both episodes and unique patients
yearly_summary <- df_recurrent %>%
  group_by(year) %>%
  summarise(
    total_episodes = n(),
    unique_patients = n_distinct(patid),
    .groups = "drop"
  )

#episodes_per_patient_year
cases_per_year
yearly_summary

cases_per_year <- df_recurrent %>%
  distinct(patid, year) %>%
  count(year, name = "cases")
cases_per_year

write.csv(cases_per_year, file="cases_per_year_t1.csv")

cases_per_year <- df_recurrent %>%
  count(year, name = "cases")
cases_per_year
write.csv(cases_per_year, file="cases_per_year_t12.csv")



capabilities("cairo")
library(ggplot2)
library(dplyr)


incidence_data <- cases_per_year %>%
  left_join(annual_py, by = "year") %>%
  filter(year >= 2001 & year <= 2022) %>%
  mutate(
    incidence_rate = cases / total_person_years * 100000
  )



p1<-ggplot(incidence_data, aes(x = year, y = incidence_rate)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_x_continuous(
    breaks = 2001:2022,
    limits = c(2001, 2022)
  ) +
  labs(
    x = "Year",
    y = "Incidence rate per 100,000 person-years",
    title = ""
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

tiff(
  filename = "Type1_incidence_rate_2001_2022.tiff",
  width = 9,
  height = 5,
  units = "in",
  res = 300,
  compression = "lzw",
  type = "cairo"
)

print(p1)

dev.off()


# Optional: save incidence data
write.csv(incidence_data, file = "incidence_rate_2001_2022_type1.csv", row.names = FALSE)



########################################################################################
###############################  type2 #################################################
########################################################################################

setwd("")

df<-read.csv("DKA_Full_Cohort.csv")
names(df)
length(unique(df$patid))

dataset_type2 <- df[
  !is.na(df$EXPOSED_TYPE2DIABETES_DATE) &
    df$EXPOSED_TYPE2DIABETES_DATE != "",
]

df<-dataset_type2 
dim(df)

library(dplyr)
library(lubridate)
library(tidyr)

df %>%
  mutate(year = year(as.Date(INDEX_DATE))) %>%
  group_by(patid, year) %>%
  summarise(n = n(), .groups = "drop")
#df

df %>%
  mutate(year = lubridate::year(as.Date(INDEX_DATE))) %>%
  distinct(patid, year)

annual_count <- df %>%
  mutate(year = year(as.Date(INDEX_DATE))) %>%
  count(year, name = "annual_count")
annual_count


# Replace these with your real column names
# patient_id, epistart, death_date, transfer_date, collection_date

far_future <- as.Date("2999-12-31")

person_years <- df %>%
  mutate(
    epistart        = as.Date(INDEX_DATE),
    death_date      = as.Date(DEATH_DATE),
    transfer_date   = as.Date(TRANSFER_DATE),
    collection_date = as.Date(COLLECTION_DATE),
    
    # earliest of death, transfer, collection
    overall_exit = pmin(
      coalesce(death_date, far_future),
      coalesce(transfer_date, far_future),
      coalesce(collection_date, far_future)
    )
  ) %>%
  # keep valid follow-up only
  filter(!is.na(epistart), overall_exit >= epistart) %>%
  
  # create all calendar years from epistart year to exit year
  rowwise() %>%
  mutate(year = list(seq(year(epistart), year(overall_exit)))) %>%
  unnest(year) %>%
  ungroup() %>%
  
  # define annual start and annual exit
  mutate(
    year_start  = as.Date(paste0(year, "-01-01")),
    year_end    = as.Date(paste0(year, "-12-31")),
    
    annual_start = pmax(epistart, year_start),
    annual_exit  = pmin(overall_exit, year_end),
    
    # your formula exactly
    person_year = as.numeric(annual_exit - annual_start) / 365.25
  ) %>%
  
  # keep non-negative person-time
  filter(person_year >= 0) %>%
  select(patid, year, epistart, overall_exit, annual_start, annual_exit, person_year)

##person_years

###################


annual_py <- person_years %>%
  group_by(year) %>%
  summarise(total_person_years = sum(person_year, na.rm = TRUE), .groups = "drop")

annual_py



#write.csv(person_years, file="person_years.csv")
write.csv(annual_py, file="annual_py_type2.csv")




#########################################  Cases ###############################



df1<-read.csv("data_DKA.csv")

patid_type1_exposed <- df1[
  df1$Exposed == 1 & df1$type == "type2",
  "patid",
  drop = FALSE
]
# Remove duplicate patid
patid_type1_exposed <- unique(patid_type1_exposed)

############################
df <- read.csv("DKA_DATA_HES.csv")
names(df)
dim(df)
length(unique(df$patid))

merged_data <- merge(
  patid_type1_exposed,
  df,
  by = "patid"
)


# Check merged data
dim(merged_data)
length(unique(merged_data$patid))
df<-merged_data


library(dplyr)
library(lubridate)

df <- df %>%
  mutate(
    epistart_date = as.Date(epistart),
    year = year(epistart_date)
  ) %>%
  filter(year >= 2001 & year <= 2023)

length(unique(df$patid))

# Keep recurrent events
# Remove this distinct() line if you want to keep every row exactly as recorded
df_recurrent <- df %>%
  distinct(patid, epistart_date, .keep_all = TRUE)

dim(df_recurrent)

# Count number of episodes for each patient in each year
episodes_per_patient_year <- df_recurrent %>%
  count(patid, year, name = "n_episodes")

# Count total number of DKA episodes in each year
cases_per_year <- df_recurrent %>%
  count(year, name = "cases")

# Optional: yearly summary with both episodes and unique patients
yearly_summary <- df_recurrent %>%
  group_by(year) %>%
  summarise(
    total_episodes = n(),
    unique_patients = n_distinct(patid),
    .groups = "drop"
  )

#episodes_per_patient_year
cases_per_year
yearly_summary

cases_per_year <- df_recurrent %>%
  distinct(patid, year) %>%
  count(year, name = "cases")
cases_per_year

write.csv(cases_per_year, file="cases_per_year_t2.csv")

cases_per_year <- df_recurrent %>%
  count(year, name = "cases")
cases_per_year
write.csv(cases_per_year, file="cases_per_year_t21.csv")




capabilities("cairo")
library(ggplot2)
library(dplyr)


incidence_data <- cases_per_year %>%
  left_join(annual_py, by = "year") %>%
  filter(year >= 2001 & year <= 2022) %>%
  mutate(
    incidence_rate = cases / total_person_years * 100000
  )



p1<-ggplot(incidence_data, aes(x = year, y = incidence_rate)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_x_continuous(
    breaks = 2001:2022,
    limits = c(2001, 2022)
  ) +
  labs(
    x = "Year",
    y = "Incidence rate per 100,000 person-years",
    title = ""
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

tiff(
  filename = "Type2_incidence_rate_2001_2022.tiff",
  width = 9,
  height = 5,
  units = "in",
  res = 300,
  compression = "lzw",
  type = "cairo"
)

print(p1)

dev.off()

# Optional: save incidence data
write.csv(incidence_data, file = "incidence_rate_2001_2022_type2.csv", row.names = FALSE)


################################################################################
########################## R code for age subgroup of type1 ####################
################################################################################


############################### start of Type 1 with under 18 ##################

setwd("")


df<-read.csv("DKA_Full_Cohort.csv")
names(df)
length(unique(df$patid))

dataset_type1 <- df[
  !is.na(df$EXPOSED_TYPE1DM_11_3_21_BIRM_CAM_DATE) &
    df$EXPOSED_TYPE1DM_11_3_21_BIRM_CAM_DATE != "",
]

df<-dataset_type1 
dim(df)

##################



df$NewIndexDate<- as.Date(df$epistart, format ="%Y-%m-%d")               #Create a new transfer variable
df$YearofBirth<- as.Date(df$YEAR_OF_BIRTH, format ="%Y-%m-%d")           #Create a new YearofBirth variable

df$AGE_EpiIndex <- as.numeric(difftime(
  df$NewIndexDate,
  df$YearofBirth,
  units = "days"
)) / 365.25


mean(df$Age_EpiIndex)

df_under18 <- df[df$AGE_EpiIndex < 18, ]

dim(df_under18)

##############################################
df<-df_under18  ## UNDER 18 GROUP
#############################################


library(dplyr)
library(lubridate)
library(tidyr)

df %>%
  mutate(year = year(as.Date(INDEX_DATE))) %>%
  group_by(patid, year) %>%
  summarise(n = n(), .groups = "drop")
#df

df %>%
  mutate(year = lubridate::year(as.Date(INDEX_DATE))) %>%
  distinct(patid, year)

annual_count <- df %>%
  mutate(year = year(as.Date(INDEX_DATE))) %>%
  count(year, name = "annual_count")
annual_count


# Replace these with your real column names
# patient_id, epistart, death_date, transfer_date, collection_date

far_future <- as.Date("2999-12-31")

person_years <- df %>%
  mutate(
    epistart        = as.Date(INDEX_DATE),
    death_date      = as.Date(DEATH_DATE),
    transfer_date   = as.Date(TRANSFER_DATE),
    collection_date = as.Date(COLLECTION_DATE),
    
    # earliest of death, transfer, collection
    overall_exit = pmin(
      coalesce(death_date, far_future),
      coalesce(transfer_date, far_future),
      coalesce(collection_date, far_future)
    )
  ) %>%
  # keep valid follow-up only
  filter(!is.na(epistart), overall_exit >= epistart) %>%
  
  # create all calendar years from epistart year to exit year
  rowwise() %>%
  mutate(year = list(seq(year(epistart), year(overall_exit)))) %>%
  unnest(year) %>%
  ungroup() %>%
  
  # define annual start and annual exit
  mutate(
    year_start  = as.Date(paste0(year, "-01-01")),
    year_end    = as.Date(paste0(year, "-12-31")),
    
    annual_start = pmax(epistart, year_start),
    annual_exit  = pmin(overall_exit, year_end),
    
    # your formula exactly
    person_year = as.numeric(annual_exit - annual_start) / 365.25
  ) %>%
  
  # keep non-negative person-time
  filter(person_year >= 0) %>%
  select(patid, year, epistart, overall_exit, annual_start, annual_exit, person_year)

##person_years

###################


annual_py <- person_years %>%
  group_by(year) %>%
  summarise(total_person_years = sum(person_year, na.rm = TRUE), .groups = "drop")

annual_py



#write.csv(person_years, file="person_years.csv")
write.csv(annual_py, file="annual_py_type1_under18.csv")

#########################################  Cases ###############################

df1<-read.csv("data_DKA.csv")

##################
df1$NewIndexDate<- as.Date(df1$epistart, format ="%Y-%m-%d")               #Create a new transfer variable
df1$YearofBirth<- as.Date(df1$YEAR_OF_BIRTH, format ="%Y-%m-%d")           #Create a new YearofBirth variable

df1$AGE_EpiIndex <- as.numeric(difftime(
  df1$NewIndexDate,
  df1$YearofBirth,
  units = "days"
)) / 365.25


patid_type1_exposed_under18 <- df1[
  df1$Exposed == 1 &
    df1$type == "type1" &
    df1$AGE_EpiIndex < 18,
  "patid",
  drop = FALSE
]

# Remove duplicate patid
patid_type1_exposed_under18 <- unique(patid_type1_exposed_under18)



############################

df <- read.csv("DKA_DATA_HES.csv")
names(df)
dim(df)
length(unique(df$patid))

merged_data <- merge(
  patid_type1_exposed_under18,
  df,
  by = "patid"
)


# Check merged data
dim(merged_data)
length(unique(merged_data$patid))
df<-merged_data




library(dplyr)
library(lubridate)

df <- df %>%
  mutate(
    epistart_date = as.Date(epistart),
    year = year(epistart_date)
  ) %>%
  filter(year >= 2001 & year <= 2023)

length(unique(df$patid))

# Keep recurrent events
# Remove this distinct() line if you want to keep every row exactly as recorded
df_recurrent <- df %>%
  distinct(patid, epistart_date, .keep_all = TRUE)

dim(df_recurrent)

# Count number of episodes for each patient in each year
episodes_per_patient_year <- df_recurrent %>%
  count(patid, year, name = "n_episodes")

# Count total number of DKA episodes in each year
cases_per_year <- df_recurrent %>%
  count(year, name = "cases")

# Optional: yearly summary with both episodes and unique patients
yearly_summary <- df_recurrent %>%
  group_by(year) %>%
  summarise(
    total_episodes = n(),
    unique_patients = n_distinct(patid),
    .groups = "drop"
  )

#episodes_per_patient_year
cases_per_year
yearly_summary

cases_per_year <- df_recurrent %>%
  distinct(patid, year) %>%
  count(year, name = "cases")
cases_per_year

write.csv(cases_per_year, file="cases_per_year_t1_under18.csv")

cases_per_year <- df_recurrent %>%
  count(year, name = "cases")
cases_per_year
write.csv(cases_per_year, file="cases_per_year_t12_under18.csv")

# Incidence rate plot: 2001 to 2022
#########################################


capabilities("cairo")
library(ggplot2)
library(dplyr)


incidence_data <- cases_per_year %>%
  left_join(annual_py, by = "year") %>%
  filter(year >= 2001 & year <= 2022) %>%
  mutate(
    incidence_rate = cases / total_person_years * 100000
  )



p1<-ggplot(incidence_data, aes(x = year, y = incidence_rate)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_x_continuous(
    breaks = 2001:2022,
    limits = c(2001, 2022)
  ) +
  labs(
    x = "Year",
    y = "Incidence rate per 100,000 person-years",
    title = "Annual Incidence Rate of Type1 with age under 18, 2001–2022"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

tiff(
  filename = "Type1_under18_incidence_rate_2001_2022.tiff",
  width = 9,
  height = 5,
  units = "in",
  res = 300,
  compression = "lzw",
  type = "cairo"
)

print(p1)

dev.off()


# Optional: save incidence data
write.csv(incidence_data, file = "incidence_rate_2001_2022_type1_under18.csv", row.names = FALSE)

################################################################################
############################### End of Type 1 with under 18 ####################
################################################################################


############################### start of Type 1 with over 18 ###################

df<-read.csv("DKA_Full_Cohort.csv")
names(df)
length(unique(df$patid))

dataset_type1 <- df[
  !is.na(df$EXPOSED_TYPE1DM_11_3_21_BIRM_CAM_DATE) &
    df$EXPOSED_TYPE1DM_11_3_21_BIRM_CAM_DATE != "",
]

df<-dataset_type1 
dim(df)

##################
df$NewIndexDate<- as.Date(df$epistart, format ="%Y-%m-%d")               #Create a new transfer variable
df$YearofBirth<- as.Date(df$YEAR_OF_BIRTH, format ="%Y-%m-%d")           #Create a new YearofBirth variable

df$AGE_EpiIndex <- as.numeric(difftime(
  df$NewIndexDate,
  df$YearofBirth,
  units = "days"
)) / 365.25


mean(df$AGE_EpiIndex)


df_over18 <-df[df$AGE_EpiIndex >=18, ]
dim(df_over18)

##############################################
df<-df_over18  ## OVER 18 GROUP
#############################################


library(dplyr)
library(lubridate)
library(tidyr)

df %>%
  mutate(year = year(as.Date(INDEX_DATE))) %>%
  group_by(patid, year) %>%
  summarise(n = n(), .groups = "drop")
#df

df %>%
  mutate(year = lubridate::year(as.Date(INDEX_DATE))) %>%
  distinct(patid, year)

annual_count <- df %>%
  mutate(year = year(as.Date(INDEX_DATE))) %>%
  count(year, name = "annual_count")
annual_count


# Replace these with your real column names
# patient_id, epistart, death_date, transfer_date, collection_date

far_future <- as.Date("2999-12-31")

person_years <- df %>%
  mutate(
    epistart        = as.Date(INDEX_DATE),
    death_date      = as.Date(DEATH_DATE),
    transfer_date   = as.Date(TRANSFER_DATE),
    collection_date = as.Date(COLLECTION_DATE),
    
    # earliest of death, transfer, collection
    overall_exit = pmin(
      coalesce(death_date, far_future),
      coalesce(transfer_date, far_future),
      coalesce(collection_date, far_future)
    )
  ) %>%
  # keep valid follow-up only
  filter(!is.na(epistart), overall_exit >= epistart) %>%
  
  # create all calendar years from epistart year to exit year
  rowwise() %>%
  mutate(year = list(seq(year(epistart), year(overall_exit)))) %>%
  unnest(year) %>%
  ungroup() %>%
  
  # define annual start and annual exit
  mutate(
    year_start  = as.Date(paste0(year, "-01-01")),
    year_end    = as.Date(paste0(year, "-12-31")),
    
    annual_start = pmax(epistart, year_start),
    annual_exit  = pmin(overall_exit, year_end),
    
    # your formula exactly
    person_year = as.numeric(annual_exit - annual_start) / 365.25
  ) %>%
  
  # keep non-negative person-time
  filter(person_year >= 0) %>%
  select(patid, year, epistart, overall_exit, annual_start, annual_exit, person_year)

##person_years

###################


annual_py <- person_years %>%
  group_by(year) %>%
  summarise(total_person_years = sum(person_year, na.rm = TRUE), .groups = "drop")

annual_py



#write.csv(person_years, file="person_years.csv")
write.csv(annual_py, file="annual_py_type1_over18.csv")




#########################################  Cases ###############################



df1<-read.csv("data_DKA.csv")

##################

df1$NewIndexDate<- as.Date(df1$epistart, format ="%Y-%m-%d")               #Create a new transfer variable
df1$YearofBirth<- as.Date(df1$YEAR_OF_BIRTH, format ="%Y-%m-%d")           #Create a new YearofBirth variable

df1$AGE_EpiIndex <- as.numeric(difftime(
  df1$NewIndexDate,
  df1$YearofBirth,
  units = "days"
)) / 365.25


patid_type1_exposed_over18 <- df1[
  df1$Exposed == 1 &
    df1$type == "type1" &
    df1$AGE_EpiIndex >= 18,
  "patid",
  drop = FALSE
]

# Remove duplicate patid
patid_type1_exposed_over18 <- unique(patid_type1_exposed_over18)



############################

df <- read.csv("DKA_DATA_HES.csv")
names(df)
dim(df)
length(unique(df$patid))

merged_data <- merge(
  patid_type1_exposed_over18,
  df,
  by = "patid"
)


# Check merged data
dim(merged_data)
length(unique(merged_data$patid))
df<-merged_data




library(dplyr)
library(lubridate)

df <- df %>%
  mutate(
    epistart_date = as.Date(epistart),
    year = year(epistart_date)
  ) %>%
  filter(year >= 2001 & year <= 2023)

length(unique(df$patid))

# Keep recurrent events
# Remove this distinct() line if you want to keep every row exactly as recorded
df_recurrent <- df %>%
  distinct(patid, epistart_date, .keep_all = TRUE)

dim(df_recurrent)

# Count number of episodes for each patient in each year
episodes_per_patient_year <- df_recurrent %>%
  count(patid, year, name = "n_episodes")

# Count total number of DKA episodes in each year
cases_per_year <- df_recurrent %>%
  count(year, name = "cases")

# Optional: yearly summary with both episodes and unique patients
yearly_summary <- df_recurrent %>%
  group_by(year) %>%
  summarise(
    total_episodes = n(),
    unique_patients = n_distinct(patid),
    .groups = "drop"
  )

#episodes_per_patient_year
cases_per_year
yearly_summary

cases_per_year <- df_recurrent %>%
  distinct(patid, year) %>%
  count(year, name = "cases")
cases_per_year

write.csv(cases_per_year, file="cases_per_year_t1_over18.csv")

cases_per_year <- df_recurrent %>%
  count(year, name = "cases")
cases_per_year
write.csv(cases_per_year, file="cases_per_year_t12_over18.csv")

# Incidence rate plot: 2001 to 2022
#########################################
#options(repos = c(CRAN = "https://cloud.r-project.org"))
#install.packages("ragg")
#library(ragg)

capabilities("cairo")
library(ggplot2)
library(dplyr)


incidence_data <- cases_per_year %>%
  left_join(annual_py, by = "year") %>%
  filter(year >= 2001 & year <= 2022) %>%
  mutate(
    incidence_rate = cases / total_person_years * 100000
  )



p1<-ggplot(incidence_data, aes(x = year, y = incidence_rate)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_x_continuous(
    breaks = 2001:2022,
    limits = c(2001, 2022)
  ) +
  labs(
    x = "Year",
    y = "Incidence rate per 100,000 person-years",
    title = "Annual Incidence Rate of Type1 with age over 18, 2001–2022"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

tiff(
  filename = "Type1_over18_incidence_rate_2001_2022.tiff",
  width = 9,
  height = 5,
  units = "in",
  res = 300,
  compression = "lzw",
  type = "cairo"
)

print(p1)

dev.off()


# Optional: save incidence data
write.csv(incidence_data, file = "incidence_rate_2001_2022_type1_over18.csv", row.names = FALSE)
################################################################################
############################### End of Type 1 with over 18 #####################




########################## R code for age subgroup of type2 ####################

################################################################################
############################### start of Type 2 with under 18 ##################
################################################################################

setwd("")


df<-read.csv("DKA_Full_Cohort.csv")
names(df)
length(unique(df$patid))

dataset_type2 <- df[
  !is.na(df$EXPOSED_TYPE2DIABETES_DATE) &
    df$EXPOSED_TYPE2DIABETES_DATE != "",
]

df<-dataset_type2 
dim(df)

##################



df$NewIndexDate<- as.Date(df$epistart, format ="%Y-%m-%d")               #Create a new transfer variable
df$YearofBirth<- as.Date(df$YEAR_OF_BIRTH, format ="%Y-%m-%d")           #Create a new YearofBirth variable

df$AGE_EpiIndex <- as.numeric(difftime(
  df$NewIndexDate,
  df$YearofBirth,
  units = "days"
)) / 365.25


mean(df$Age_EpiIndex)

df_under18 <- df[df$AGE_EpiIndex < 18, ]

dim(df_under18)

##############################################
df<-df_under18  ## UNDER 18 GROUP
#############################################


library(dplyr)
library(lubridate)
library(tidyr)

df %>%
  mutate(year = year(as.Date(INDEX_DATE))) %>%
  group_by(patid, year) %>%
  summarise(n = n(), .groups = "drop")
#df

df %>%
  mutate(year = lubridate::year(as.Date(INDEX_DATE))) %>%
  distinct(patid, year)

annual_count <- df %>%
  mutate(year = year(as.Date(INDEX_DATE))) %>%
  count(year, name = "annual_count")
annual_count


# Replace these with your real column names
# patient_id, epistart, death_date, transfer_date, collection_date

far_future <- as.Date("2999-12-31")

person_years <- df %>%
  mutate(
    epistart        = as.Date(INDEX_DATE),
    death_date      = as.Date(DEATH_DATE),
    transfer_date   = as.Date(TRANSFER_DATE),
    collection_date = as.Date(COLLECTION_DATE),
    
    # earliest of death, transfer, collection
    overall_exit = pmin(
      coalesce(death_date, far_future),
      coalesce(transfer_date, far_future),
      coalesce(collection_date, far_future)
    )
  ) %>%
  # keep valid follow-up only
  filter(!is.na(epistart), overall_exit >= epistart) %>%
  
  # create all calendar years from epistart year to exit year
  rowwise() %>%
  mutate(year = list(seq(year(epistart), year(overall_exit)))) %>%
  unnest(year) %>%
  ungroup() %>%
  
  # define annual start and annual exit
  mutate(
    year_start  = as.Date(paste0(year, "-01-01")),
    year_end    = as.Date(paste0(year, "-12-31")),
    
    annual_start = pmax(epistart, year_start),
    annual_exit  = pmin(overall_exit, year_end),
    
    # your formula exactly
    person_year = as.numeric(annual_exit - annual_start) / 365.25
  ) %>%
  
  # keep non-negative person-time
  filter(person_year >= 0) %>%
  select(patid, year, epistart, overall_exit, annual_start, annual_exit, person_year)

##person_years

###################


annual_py <- person_years %>%
  group_by(year) %>%
  summarise(total_person_years = sum(person_year, na.rm = TRUE), .groups = "drop")

annual_py



#write.csv(person_years, file="person_years.csv")
write.csv(annual_py, file="annual_py_type2_under18.csv")




#########################################  Cases ###############################



df1<-read.csv("data_DKA.csv")

##################
df1$NewIndexDate<- as.Date(df1$epistart, format ="%Y-%m-%d")               #Create a new transfer variable
df1$YearofBirth<- as.Date(df1$YEAR_OF_BIRTH, format ="%Y-%m-%d")           #Create a new YearofBirth variable

df1$AGE_EpiIndex <- as.numeric(difftime(
  df1$NewIndexDate,
  df1$YearofBirth,
  units = "days"
)) / 365.25






patid_type1_exposed_under18 <- df1[
  df1$Exposed == 1 &
    df1$type == "type2" &
    df1$AGE_EpiIndex < 18,
  "patid",
  drop = FALSE
]

# Remove duplicate patid
patid_type1_exposed_under18 <- unique(patid_type1_exposed_under18)



############################

df <- read.csv("DKA_DATA_HES.csv")
names(df)
dim(df)
length(unique(df$patid))

merged_data <- merge(
  patid_type1_exposed_under18,
  df,
  by = "patid"
)


# Check merged data
dim(merged_data)
length(unique(merged_data$patid))
df<-merged_data




library(dplyr)
library(lubridate)

df <- df %>%
  mutate(
    epistart_date = as.Date(epistart),
    year = year(epistart_date)
  ) %>%
  filter(year >= 2001 & year <= 2023)

length(unique(df$patid))

# Keep recurrent events
# Remove this distinct() line if you want to keep every row exactly as recorded
df_recurrent <- df %>%
  distinct(patid, epistart_date, .keep_all = TRUE)

dim(df_recurrent)

# Count number of episodes for each patient in each year
episodes_per_patient_year <- df_recurrent %>%
  count(patid, year, name = "n_episodes")

# Count total number of DKA episodes in each year
cases_per_year <- df_recurrent %>%
  count(year, name = "cases")

# Optional: yearly summary with both episodes and unique patients
yearly_summary <- df_recurrent %>%
  group_by(year) %>%
  summarise(
    total_episodes = n(),
    unique_patients = n_distinct(patid),
    .groups = "drop"
  )

#episodes_per_patient_year
cases_per_year
yearly_summary

cases_per_year <- df_recurrent %>%
  distinct(patid, year) %>%
  count(year, name = "cases")
cases_per_year

write.csv(cases_per_year, file="cases_per_year_t2_under18.csv")

cases_per_year <- df_recurrent %>%
  count(year, name = "cases")
cases_per_year
write.csv(cases_per_year, file="cases_per_year_t22_under18.csv")

# Incidence rate plot: 2001 to 2022
#########################################
#options(repos = c(CRAN = "https://cloud.r-project.org"))
#install.packages("ragg")
#library(ragg)

capabilities("cairo")
library(ggplot2)
library(dplyr)


incidence_data <- cases_per_year %>%
  left_join(annual_py, by = "year") %>%
  filter(year >= 2001 & year <= 2022) %>%
  mutate(
    incidence_rate = cases / total_person_years * 100000
  )



p1<-ggplot(incidence_data, aes(x = year, y = incidence_rate)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_x_continuous(
    breaks = 2001:2022,
    limits = c(2001, 2022)
  ) +
  labs(
    x = "Year",
    y = "Incidence rate per 100,000 person-years",
    title = "Annual Incidence Rate of Type2 with age under 18, 2001–2022"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

tiff(
  filename = "Type2_under18_incidence_rate_2001_2022.tiff",
  width = 9,
  height = 5,
  units = "in",
  res = 300,
  compression = "lzw",
  type = "cairo"
)

print(p1)

dev.off()


# Optional: save incidence data
write.csv(incidence_data, file = "incidence_rate_2001_2022_type2_under18.csv", row.names = FALSE)

################################################################################
############################### End of Type 2 with under 18 ####################
################################################################################



############################### start of Type 2 with over 18 ###################


df<-read.csv("DKA_Full_Cohort.csv")
names(df)
length(unique(df$patid))

dataset_type2 <- df[
  !is.na(df$EXPOSED_TYPE2DIABETES_DATE) &
    df$EXPOSED_TYPE2DIABETES_DATE != "",
]

df<-dataset_type2 
dim(df)


##################
df$NewIndexDate<- as.Date(df$epistart, format ="%Y-%m-%d")               #Create a new transfer variable
df$YearofBirth<- as.Date(df$YEAR_OF_BIRTH, format ="%Y-%m-%d")           #Create a new YearofBirth variable

df$AGE_EpiIndex <- as.numeric(difftime(
  df$NewIndexDate,
  df$YearofBirth,
  units = "days"
)) / 365.25


mean(df$AGE_EpiIndex)


df_over18 <-df[df$AGE_EpiIndex >=18, ]
dim(df_over18)

##############################################
df<-df_over18  ## OVER 18 GROUP
#############################################


library(dplyr)
library(lubridate)
library(tidyr)

df %>%
  mutate(year = year(as.Date(INDEX_DATE))) %>%
  group_by(patid, year) %>%
  summarise(n = n(), .groups = "drop")
#df

df %>%
  mutate(year = lubridate::year(as.Date(INDEX_DATE))) %>%
  distinct(patid, year)

annual_count <- df %>%
  mutate(year = year(as.Date(INDEX_DATE))) %>%
  count(year, name = "annual_count")
annual_count


# Replace these with your real column names
# patient_id, epistart, death_date, transfer_date, collection_date

far_future <- as.Date("2999-12-31")

person_years <- df %>%
  mutate(
    epistart        = as.Date(INDEX_DATE),
    death_date      = as.Date(DEATH_DATE),
    transfer_date   = as.Date(TRANSFER_DATE),
    collection_date = as.Date(COLLECTION_DATE),
    
    # earliest of death, transfer, collection
    overall_exit = pmin(
      coalesce(death_date, far_future),
      coalesce(transfer_date, far_future),
      coalesce(collection_date, far_future)
    )
  ) %>%
  # keep valid follow-up only
  filter(!is.na(epistart), overall_exit >= epistart) %>%
  
  # create all calendar years from epistart year to exit year
  rowwise() %>%
  mutate(year = list(seq(year(epistart), year(overall_exit)))) %>%
  unnest(year) %>%
  ungroup() %>%
  
  # define annual start and annual exit
  mutate(
    year_start  = as.Date(paste0(year, "-01-01")),
    year_end    = as.Date(paste0(year, "-12-31")),
    
    annual_start = pmax(epistart, year_start),
    annual_exit  = pmin(overall_exit, year_end),
    
    # your formula exactly
    person_year = as.numeric(annual_exit - annual_start) / 365.25
  ) %>%
  
  # keep non-negative person-time
  filter(person_year >= 0) %>%
  select(patid, year, epistart, overall_exit, annual_start, annual_exit, person_year)

##person_years

###################


annual_py <- person_years %>%
  group_by(year) %>%
  summarise(total_person_years = sum(person_year, na.rm = TRUE), .groups = "drop")

annual_py



#write.csv(person_years, file="person_years.csv")
write.csv(annual_py, file="annual_py_type2_over18.csv")




#########################################  Cases ###############################



df1<-read.csv("data_DKA.csv")

##################

df1$NewIndexDate<- as.Date(df1$epistart, format ="%Y-%m-%d")               #Create a new transfer variable
df1$YearofBirth<- as.Date(df1$YEAR_OF_BIRTH, format ="%Y-%m-%d")           #Create a new YearofBirth variable

df1$AGE_EpiIndex <- as.numeric(difftime(
  df1$NewIndexDate,
  df1$YearofBirth,
  units = "days"
)) / 365.25


patid_type1_exposed_over18 <- df1[
  df1$Exposed == 1 &
    df1$type == "type2" &
    df1$AGE_EpiIndex >= 18,
  "patid",
  drop = FALSE
]

# Remove duplicate patid
patid_type1_exposed_over18 <- unique(patid_type1_exposed_over18)



############################

df <- read.csv("DKA_DATA_HES.csv")
names(df)
dim(df)
length(unique(df$patid))

merged_data <- merge(
  patid_type1_exposed_over18,
  df,
  by = "patid"
)


# Check merged data
dim(merged_data)
length(unique(merged_data$patid))
df<-merged_data




library(dplyr)
library(lubridate)

df <- df %>%
  mutate(
    epistart_date = as.Date(epistart),
    year = year(epistart_date)
  ) %>%
  filter(year >= 2001 & year <= 2023)

length(unique(df$patid))

# Keep recurrent events
# Remove this distinct() line if you want to keep every row exactly as recorded
df_recurrent <- df %>%
  distinct(patid, epistart_date, .keep_all = TRUE)

dim(df_recurrent)

# Count number of episodes for each patient in each year
episodes_per_patient_year <- df_recurrent %>%
  count(patid, year, name = "n_episodes")

# Count total number of DKA episodes in each year
cases_per_year <- df_recurrent %>%
  count(year, name = "cases")

# Optional: yearly summary with both episodes and unique patients
yearly_summary <- df_recurrent %>%
  group_by(year) %>%
  summarise(
    total_episodes = n(),
    unique_patients = n_distinct(patid),
    .groups = "drop"
  )

#episodes_per_patient_year
cases_per_year
yearly_summary

cases_per_year <- df_recurrent %>%
  distinct(patid, year) %>%
  count(year, name = "cases")
cases_per_year

write.csv(cases_per_year, file="cases_per_year_t2_over18.csv")

cases_per_year <- df_recurrent %>%
  count(year, name = "cases")
cases_per_year
write.csv(cases_per_year, file="cases_per_year_t22_over18.csv")

# Incidence rate plot: 2001 to 2022
#########################################
#options(repos = c(CRAN = "https://cloud.r-project.org"))
#install.packages("ragg")
#library(ragg)

capabilities("cairo")
library(ggplot2)
library(dplyr)


incidence_data <- cases_per_year %>%
  left_join(annual_py, by = "year") %>%
  filter(year >= 2001 & year <= 2022) %>%
  mutate(
    incidence_rate = cases / total_person_years * 100000
  )



p1<-ggplot(incidence_data, aes(x = year, y = incidence_rate)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_x_continuous(
    breaks = 2001:2022,
    limits = c(2001, 2022)
  ) +
  labs(
    x = "Year",
    y = "Incidence rate per 100,000 person-years",
    title = "Annual Incidence Rate of Type2 with age over 18, 2001–2022"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

tiff(
  filename = "Type2_over18_incidence_rate_2001_2022.tiff",
  width = 9,
  height = 5,
  units = "in",
  res = 300,
  compression = "lzw",
  type = "cairo"
)

print(p1)

dev.off()


# Optional: save incidence data
write.csv(incidence_data, file = "incidence_rate_2001_2022_type2_over18.csv", row.names = FALSE)

################################################################################
############################### End of Type 2 with over 18 #####################
################################################################################

################################### The end ####################################
