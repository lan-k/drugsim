# 500 replications per scenario, giving 24,000 simulated datasets.
# 
# Before evaluating the performance of WCE estimation, 
# it is important to establish that PermAlgo generates data 
# consistent with the specified true model.
# The following function fits a Cox model using the known true WCE. 
# This is a validation model, not the model we ultimately want to evaluate.
# 

source("1_gen_data.R")

# ============================================================
# Repeat simulations and validate true model recovery
# ============================================================

run_simulation_study <- function(
    design = simulation_design,
    reps = 500,
    n = 500,
    max_time = 462,
    base_seed = 100000
) {
  
  results <- vector(
    "list",
    nrow(design) * reps
  )
  
  k <- 0
  
  for (j in seq_len(nrow(design))) {
    
    s <- design[j, ]
    
    message(
      "Scenario ", j, " of ", nrow(design)
    )
    
    for (r in seq_len(reps)) {
      
      k <- k + 1
      
      dat <- simulate_wce(
        
        n = n,
        max_time = max_time,
        
        cutoff = s$cutoff,
        weighting = s$weighting,
        drug_hr = s$drug_hr,
        
        seed = base_seed +
          (j - 1) * reps + r
      )
      
      # Fit model using the TRUE WCE
      fit <- tryCatch(
        
        coxph(
          Surv(Start, Stop, Event) ~
            sex + age_c + true_wce,
          data = dat
        ),
        
        error = function(e) NULL
      )
      
      if (is.null(fit)) {
        
        results[[k]] <- data.frame(
          scenario = j,
          replicate = r,
          true_cutoff = s$cutoff,
          weighting = s$weighting,
          true_hr = s$drug_hr,
          estimated_hr = NA_real_,
          se = NA_real_,
          coverage = NA
        )
        
      } else {
        
        beta <- coef(fit)["true_wce"]
        
        se <- sqrt(
          diag(vcov(fit))
        )["true_wce"]
        
        results[[k]] <- data.frame(
          
          scenario = j,
          replicate = r,
          
          true_cutoff = s$cutoff,
          weighting = s$weighting,
          true_hr = s$drug_hr,
          
          estimated_hr = exp(beta),
          
          se = se,
          
          coverage =
            (beta - 1.96 * se <= log(s$drug_hr)) &
            (beta + 1.96 * se >= log(s$drug_hr))
        )
      }
    }
  }
  
  do.call(rbind, results)
}


# ------------------------------------------------------------
# Run the study
# ------------------------------------------------------------

# Start with 10 replications to test the code
# validation_results <- run_simulation_study(
#   reps = 10
# )

# For the full study, use:
validation_results <- run_simulation_study(reps = 500)
