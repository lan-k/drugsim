# The following code constructs all combinations of the three weighting functions, 
# four cutoff periods and four drug hazard ratios.

source("0_drugsim.R")
# ------------------------------------------------------------
# Factorial simulation design
# ------------------------------------------------------------

hrlist = c(1.2, 1.5, 2.0, 2.5, 3.0)
cutoff_list = c(30, 60, 90, 120, 180, 360)

simulation_design <- expand.grid(
  
  cutoff = cutoff_list,
  
  weighting = c(
    "constant",
    "linear",
    "exponential"
  ),
  
  drug_hr = hrlist,
  
  stringsAsFactors = FALSE
)

simulation_design$scenario <- seq_len(
  nrow(simulation_design)
)

simulation_design

nrow(simulation_design)
# 48 scenarios



# ------------------------------------------------------------
# Generate one dataset per scenario
# ------------------------------------------------------------

set.seed(2026)

simulated_datasets <- vector(
  "list",
  nrow(simulation_design)
)

for (j in seq_len(nrow(simulation_design))) {
  
  s <- simulation_design[j, ]
  
  simulated_datasets[[j]] <- simulate_wce(
    
    n = 500,
    
    max_time = 462,
    
    cutoff = s$cutoff,
    
    weighting = s$weighting,
    
    drug_hr = s$drug_hr,
    
    seed = 10000 + j
  )
}

names(simulated_datasets) <- paste0(
  "scenario_",
  simulation_design$scenario
)

# Example: inspect scenario 1
head(simulated_datasets[[1]])
