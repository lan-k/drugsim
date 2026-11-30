
#Summarise the validation results

source("2_scenarios.R")

library(dplyr)

validation_summary <- validation_results %>%
  
  group_by(
    true_cutoff,
    weighting,
    true_hr
  ) %>%
  
  summarise(
    
    successful_fits = sum(
      !is.na(estimated_hr)
    ),
    
    mean_estimated_hr = mean(
      estimated_hr,
      na.rm = TRUE
    ),
    
    bias = mean(
      log(estimated_hr / true_hr),
      na.rm = TRUE
    ),
    
    coverage = mean(
      coverage,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

validation_summary




