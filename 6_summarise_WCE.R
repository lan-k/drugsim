# For a more detailed investigation, use a finer grid, such as:
# candidate_cutoffs <- seq(30, 180, by = 15)

# 5. Summarise investigations 1–5
source("5_assess_WCE.R")
library(dplyr)


# ------------------------------------------------------------
# Summary by simulation scenario
# ------------------------------------------------------------

simulation_summary <- results %>%
  
  group_by(
    true_cutoff,
    true_weighting,
    true_hr
  ) %>%
  
  summarise(
    
    # Number of successful replications
    n = n(),
    
    # Investigation 1: cutoff recovery
    cutoff_recovery = mean(
      cutoff_correct,
      na.rm = TRUE
    ),
    
    mean_cutoff_error = mean(
      cutoff_error,
      na.rm = TRUE
    ),
    
    # Investigation 2: weighting function recovery
    mean_weight_RMSE = mean(
      weight_RMSE,
      na.rm = TRUE
    ),
    
    mean_weight_correlation = mean(
      weight_correlation,
      na.rm = TRUE
    ),
    
    # Investigation 3: shape identification
    shape_recovery = mean(
      shape_correct,
      na.rm = TRUE
    ),
    
    # Investigation 4: HR recovery
    mean_estimated_HR = mean(
      estimated_hr,
      na.rm = TRUE
    ),
    
    HR_bias = mean(
      estimated_hr - true_hr,
      na.rm = TRUE
    ),
    
    HR_RMSE = sqrt(mean(
      (estimated_hr - true_hr)^2,
      na.rm = TRUE
    )),
    
    HR_bias_log = mean(
      hr_bias_log,
      na.rm = TRUE
    ),
    
    # HR when correct cutoff is supplied
    mean_HR_true_cutoff = mean(
      estimated_hr_true_cutoff,
      na.rm = TRUE
    ),
    
    # Oracle model validation
    mean_oracle_HR = mean(
      oracle_hr,
      na.rm = TRUE
    ),
    
    oracle_coverage = mean(
      oracle_coverage,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

simulation_summary
summary(simulation_summary$HR_bias)
summary(simulation_summary$HR_RMSE)

# 6. Investigate how performance changes with cutoff and HR



# ------------------------------------------------------------
# Performance by true cutoff
# ------------------------------------------------------------

cutoff_summary <- simulation_summary %>%
  
  filter(true_hr > 1) %>%
  
  group_by(true_cutoff) %>%
  
  summarise(
    
    cutoff_recovery = weighted.mean(
      cutoff_recovery, n,
      na.rm = TRUE
    ),
    
    weight_RMSE = weighted.mean(
      mean_weight_RMSE, n,
      na.rm = TRUE
    ),
    
    weight_correlation = weighted.mean(
      mean_weight_correlation, n,
      na.rm = TRUE
    ),
    
    shape_recovery = weighted.mean(
      shape_recovery, n,
      na.rm = TRUE
    ),
    
    HR_RMSE = weighted.mean(
      HR_RMSE, n,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )


# ------------------------------------------------------------
# Performance by true drug HR
# ------------------------------------------------------------

HR_summary <- simulation_summary %>%
  
  group_by(true_hr) %>%
  
  summarise(
    
    cutoff_recovery = weighted.mean(
      cutoff_recovery, n,
      na.rm = TRUE
    ),
    
    weight_RMSE = weighted.mean(
      mean_weight_RMSE, n,
      na.rm = TRUE
    ),
    
    weight_correlation = weighted.mean(
      mean_weight_correlation, n,
      na.rm = TRUE
    ),
    
    shape_recovery = weighted.mean(
      shape_recovery, n,
      na.rm = TRUE
    ),
    
    HR_bias = weighted.mean(
      HR_bias, n,
      na.rm = TRUE
    ),
    
    HR_RMSE = weighted.mean(
      HR_RMSE, n,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )


cutoff_summary
HR_summary

# 7. Graphical summaries
# generate five plots to make the simulation results easier to interpret.



library(ggplot2)

# 1. Probability of recovering the true cutoff

ggplot(
  cutoff_summary,
  aes(x = true_cutoff,
      y = cutoff_recovery)
) +
  geom_line() +
  geom_point(size = 3) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    x = "True cutoff (days)",
    y = "Proportion correctly identified",
    title = "Recovery of true cutoff"
  ) +
  theme_minimal()


# 2. Weighting function RMSE by true cutoff

ggplot(
  cutoff_summary,
  aes(x = true_cutoff,
      y = weight_RMSE)
) +
  geom_line() +
  geom_point(size = 3) +
  labs(
    x = "True cutoff (days)",
    y = "Mean RMSE",
    title = "Weighting function estimation error"
  ) +
  theme_minimal()


# 3. Shape identification by true weighting function

ggplot(
  simulation_summary %>%
    filter(true_hr > 1) %>%
    group_by(true_weighting) %>%
    summarise(
      recovery = weighted.mean(
        shape_recovery, n,
        na.rm = TRUE
      ),
      .groups = "drop"
    ),
  aes(x = true_weighting,
      y = recovery)
) +
  geom_col() +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    x = "True weighting function",
    y = "Proportion correctly identified",
    title = "Recovery of weighting function shape"
  ) +
  theme_minimal()


# 4. HR bias by true HR

ggplot(
  HR_summary,
  aes(x = true_hr,
      y = HR_bias)
) +
  geom_line() +
  geom_point(size = 3) +
  geom_hline(yintercept = 0,
             linetype = 2) +
  labs(
    x = "True drug HR",
    y = "Mean estimation bias",
    title = "Bias in estimated drug HR"
  ) +
  theme_minimal()


# 5. HR RMSE by true HR

ggplot(
  HR_summary,
  aes(x = true_hr,
      y = HR_RMSE)
) +
  geom_line() +
  geom_point(size = 3) +
  labs(
    x = "True drug HR",
    y = "RMSE",
    title = "Accuracy of drug HR estimation"
  ) +
  theme_minimal()



