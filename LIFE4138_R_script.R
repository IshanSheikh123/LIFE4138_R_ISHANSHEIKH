
#############

# Description of code function: looks at insect growth over 21 days and exports difference in growth from day 0 to 21 as csv files

# Suggested improvements: better error handling for example check the file exists before loading it in. Maybe also gives a error message in between functions to check if any data from rows went missing. 

#############


#rm(list = ls())
library(dplyr)
library(tidyr)
# opens libary tool assuming its installed already
INPUT_CSV <- "insect_growth.csv"
OUTPUT_LONG <- "insect_growth_long.csv"
OUTPUT_SUMMARY <- "growth_summary.csv"
OUTPUT_GROWTH <- "percentage_growth.csv"
OUTPUT_GROWTH_SUMMARY <- "percentage_growth_summary.csv"
OUTPUT_WIDE <- "growth_summary_wide.csv"
OUTPUT_TRANSPOSED <- "growth_summary_transposed.csv" # creates constants that are called upon in function later in data


TREATMENTS <- c("Low", "Moderate", "High")
MEASUREMENT_DAYS <- c(0, 7, 14, 21)

load_data <- function(filename) { # loads in the file and checks for existing columns with the stated names
  
  df <- read.csv(filename)
  
  required_columns <- c(
    "individual",
    "treatment",
    "mass_day0",
    "mass_day7",
    "mass_day14",
    "mass_day21"
)

missing <- setdiff(required_columns, names(df))

if (length(missing) > 0) {         # error handling; if a column is missing it will state the error message
  stop(
    paste(
      "Missing required columns:",
      paste(missing, collapse = ", ")
    )
  )
}
if (any(duplicated(df$individual))) {
  stop("Duplicate individual identifiers found") # error handling for duplicate ids
}
mass_columns <- c(  # creates list of columns for mass on each day
  "mass_day0",
  "mass_day7",
  "mass_day14",
  "mass_day21"
)
if (!all(sapply(df[mass_columns], is.numeric))) {   # makes sure the masses are recorded as numeric values and not letters 
  stop("Body mass columns must contain numeric values")
}

return(df)
} 

reshape_data <- function(df) { # restructuring how the data looks ie make it longer rather than wider
  
  long_data <- df %>%
    pivot_longer(
      cols = starts_with("mass_day"), 
      names_to = "day",
      values_to = "mass_mg" #"mass" this is not the name called on later in the script.
    )
  
  long_data$day <- as.numeric(  # separating mass day and the number itself so the mass_day is a numeric rather than a string
    sub("mass_day", "", long_data$day)
  )
  
  return(long_data)
}


clean_data <- function(df) { # filtering certain rows within columns. Also removes entries with nothing or 0.
  
  df <- df %>%
    filter(treatment %in% TREATMENTS)  # only keeps low moderate or high
  
 # df <- df %>%
    #filter(treatment !="High") # we would be losing many of our results. we need to compare all 3 of low medium and high.
  
  df <- df %>%
    filter(day %in% MEASUREMENT_DAYS) # only keep day 0 7 14 21
  
  df <- df %>%
    filter(!is.na(mass_mg)) # remove row of mass_mg where there is nothing
  
  df <- df %>%
    filter(mass_mg > 0) # remove mass_mg where it is 0 or less
  
  df <- df %>%
    arrange(treatment, individual, day) # puts it in that order in dataframe
  
  return(df)
}

calculate_summary <- function(df) { # creates a summary table of selected columns ie mean_mass, sd_mass for each treatment done on each day
  
  summary <- df %>%
    group_by(treatment, day) %>%
    summarise(
      mean_mass = mean(mass_mg),
      sd_mass = sd(mass_mg),
      n = n(),
      .groups = "drop"
    )
  
  summary$sem <- summary$sd_mass / sqrt(summary$n) # calculating SEM
  
  summary <- summary %>%
    arrange(treatment, day) # puts it into order of treatment then day
  
  return(summary)
}

calculate_growth <- function(df) { # calculates how much the insects grew by using only day 0 and 21. It then uses those to calculate percentage growth
  
  growth_data <- df %>%
    filter(day %in% c(0, 21))
  
  growth_data <- growth_data %>%
    pivot_wider(   # makes data wider to make it easier to compare.
      id_cols = c(individual, treatment),
      names_from = day,
      values_from = mass_mg, # selects the mass_mg from those specific days
      names_prefix = "day"
    )
  
  growth_data <- growth_data %>%
    filter(!is.na(day0) & !is.na(day21)) # removes values missing day
  
  growth_data <- growth_data %>%
    mutate(
      percentage_growth = ((day21 - day0) / day0) * 100 #1000 this would give growth 10 times bigger than it should be
    ) # calculation of percentage growth
  
  growth_data <- growth_data %>%
    arrange(treatment, individual)
  # order the data like before
  return(growth_data)
}

summarise_growth <- function(df) { # calculates mean growth and sd growth of percentage growth
  
  growth_summary <- df %>%
    group_by(treatment) %>%
    summarise(
      mean_growth = mean(percentage_growth),
      sd_growth = sd(percentage_growth),
      n = n(),#n = nn() wont give anything as its the wrong function.
      .groups = "drop"
    )
  
  growth_summary$sem <- growth_summary$sd_growth / # sem for percentage growth
    sqrt(growth_summary$n)
  
  return(growth_summary) 
}
reshape_summary <- function(summary) { # making the data wide again and transpose data
  
  mean_data <- summary %>%
    select(treatment, day, mean_mass)
  
  wide_summary <- mean_data %>%
    pivot_wider(
      names_from = treatment,
      values_from = mean_mass  # row = day and column = treatment
    )
  
  wide_summary <- wide_summary %>% # arranges data in order of day
    arrange(day)
  
  mass_matrix <- as.matrix( 
    wide_summary[, TREATMENTS] # TREATMENT turned into matrix
  )
  
  transposed <- t(mass_matrix) # flips data so treatment = rows rather than columns
  
  transposed <- as.data.frame(transposed)
  
  names(transposed) <- paste0( # putting it back into the day form like it was originally
    "day",
    wide_summary$day
  )
  
  transposed$treatment <- rownames(transposed)
  
  transposed <- transposed %>%
    select(treatment, everything())
  
  return(
    list(
      wide = wide_summary, # gives wide table and transposed one
      transposed = transposed
    )
  )
}
export_results <- function(long_data,  # convert all the data in csv files
                           summary,
                           growth_data,
                           growth_summary,
                           reshaped) {
  
  write.csv(
    long_data,
    OUTPUT_LONG,
    row.names = FALSE
  )
  
  write.csv(
    summary,
    OUTPUT_SUMMARY,
    row.names = FALSE #TRUE, this is wrong. it needs to be same as others or new row names will be added.
  )
  
  write.csv(
    growth_data,
    OUTPUT_GROWTH,
    row.names = FALSE
  )
  
  write.csv(
    growth_summary,
    OUTPUT_GROWTH_SUMMARY,
    row.names = FALSE
  )
  
  write.csv(
    reshaped$wide,
    OUTPUT_WIDE,
    row.names = FALSE
  )
  
  write.csv(
    reshaped$transposed,
    OUTPUT_TRANSPOSED,
    row.names = FALSE
  )
  
  cat("All results exported successfully.\n") # when completed it will give this message
}


df <- load_data(INPUT_CSV)

long_data <- reshape_data(df)

long_data <- clean_data(long_data)

summary <- calculate_summary(long_data)

growth_data <- calculate_growth(long_data)

growth_summary <- summarise_growth(growth_data) # flow of data

reshaped <- reshape_summary(summary)

cat("\nBody mass summary:\n") # summarise data in text form for info
print(summary)

cat("\nPercentage growth summary:\n")
print(growth_summary)
#long data()
#summary()
#rowth_data()
#growth_summary
#reshaped()
#export_results()
export_results(long_data, summary, growth_data, growth_summary, reshaped) # this is needed to run the export results function that was made in middle.