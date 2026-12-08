## Still to do: modify to use the optimised WCE code
source("1_gen_data.R")

library(WCEopt)
library(survival)



# ------------------------------------------------------------
# Fit WCE models across candidate cutoffs
# ------------------------------------------------------------

# 1. Fit WCE models over candidate cutoffs
tail_days = 0 #incorporate into the code


fit_wce_grid <- function(
    dat,
    candidate_cutoffs = c(30,  90,  180, 360),
    #cutoff_list, deliberately miss some of the true cutoffs
    nknots = 1:3,
    constrained = FALSE
) {
  
  fits <- list()
  scores <- list()
  
  k <- 0
  
  for (cut in candidate_cutoffs) {
    
    fit <- tryCatch(
      
      WCEopt::WCE(
        data = dat,
        analysis = "Cox",
        nknots = nknots,
        cutoff = cut,
        constrained = constrained,
        aic = FALSE,
        id = "Id",
        event = "Event",
        start = "Start",
        stop = "Stop",
        expos = "dose",
        covariates = c("age_c", "sex"),
        wce.method = "fft",
        tail_days = tail_days
      ),
      
      error = function(e) {
        message(
          "WCE failed for cutoff ", cut,
          ": ", conditionMessage(e)
        )
        NULL
      }
    )
    
    if (is.null(fit)) next
    
    fits[[as.character(cut)]] <- fit
    
    ic <- as.numeric(fit$info.criterion)
    
    if (length(ic) != length(nknots)) {
      stop(
        "Unexpected number of information criteria ",
        "for cutoff ", cut
      )
    }
    
    for (j in seq_along(ic)) {
      
      if (!is.finite(ic[j])) next
      
      k <- k + 1
      
      scores[[k]] <- data.frame(
        cutoff = cut,
        nknots = nknots[j],
        BIC = ic[j]
      )
    }
  }
  
  if (length(scores) == 0) {
    stop("No WCE models fitted successfully.")
  }
  
  scores <- do.call(rbind, scores)
  
  best <- scores[
    which.min(scores$BIC),
  ]
  
  best_fit <- fits[[
    as.character(best$cutoff)
  ]]
  
  best_row <- which.min(
    best_fit$info.criterion
  )
  
  list(
    fits = fits,
    scores = scores,
    best_cutoff = best$cutoff,
    best_nknots = best$nknots,
    best_fit = best_fit,
    best_row = best_row,
    best_weights =
      as.numeric(best_fit$WCEmat[best_row, ])
  )
}


#2. Functions for assessing weighting function recovery


# ------------------------------------------------------------
# Generate candidate true weighting functions
# ------------------------------------------------------------

true_weight_profiles <- function(cutoff) {
  
  lag <- 0:(cutoff - 1)
  
  profiles <- list(
    
    constant = rep(1, cutoff),
    
    linear = seq(
      1, 0,
      length.out = cutoff
    ),
    
    exponential = exp(-lag / 30)
  )
  
  lapply(
    profiles,
    function(x) x / sum(x)
  )
}


# ------------------------------------------------------------
# Compare estimated and true weighting functions
# ------------------------------------------------------------

weight_metrics <- function(
    estimated,
    true,
    drug_hr
) {
  
  true_log <- log(drug_hr) * true
  
  if (drug_hr <= 1 ||
      any(!is.finite(estimated)) ||
      sd(estimated) == 0) {
    
    return(c(
      RMSE = NA,
      Correlation = NA,
      MeanBias = NA
    ))
  }
  
  weight_cor <- if (
    all(is.finite(estimated)) &&
    all(is.finite(true_log)) &&
    sd(estimated) > 0 &&
    sd(true_log) > 0
  ) {
    cor(estimated, true_log)
  } else {
    NA_real_
  }
  
  c(
    RMSE = sqrt(mean(
      (estimated - true_log)^2
    )),
    
    # Correlation = cor(
    #   estimated,
    #   true_log
    # ),
    
    Correlation = weight_cor,
    
    MeanBias = mean(
      estimated - true_log
    )
  )
}


# ------------------------------------------------------------
# Identify the closest underlying weighting shape
# ------------------------------------------------------------

identify_weight_shape <- function(
    estimated,
    cutoff
) {
  
  profiles <- true_weight_profiles(cutoff)
  
  # Normalise estimated curve to sum to one
  # to compare its shape independently of magnitude
  
  if (any(!is.finite(estimated)) ||
      sum(estimated) <= 0) {
    
    return(NA_character_)
  }
  
  estimated_shape <- estimated / sum(estimated)
  
  errors <- sapply(
    profiles,
    function(w) sqrt(mean(
      (estimated_shape[1:cutoff] - w[1:cutoff])^2
    ))
  )
  
  names(which.min(errors))
}


# 3. Function to analyse one simulated dataset


# ============================================================
# Analyse one simulation replicate
# ============================================================

analyse_wce_replication <- function(
    dat,
    true_cutoff,
    true_weighting,
    true_hr,
    candidate_cutoffs = c(30, 60, 90, 180)
) {
  
  # ----------------------------------------------------------
  # 1. Fit across candidate cutoffs
  # ----------------------------------------------------------
  
  grid <- fit_wce_grid(
    dat,
    candidate_cutoffs = candidate_cutoffs
  )
  
  if (is.null(grid)) {
    return(NULL)
  }
  
  selected_cutoff <- grid$best_cutoff
  
  # ----------------------------------------------------------
  # 2. Obtain the best model at the TRUE cutoff
  # ----------------------------------------------------------
  
  true_fit <- grid$fits[[
    as.character(true_cutoff)
  ]]
  
  if (is.null(true_fit)) {
    return(NULL)
  }
  
  true_row <- which.min(
    as.numeric(true_fit$info.criterion)
  )
  
  estimated_weights <- as.numeric(
    true_fit$WCEmat[true_row, ]
  )
  
  # ----------------------------------------------------------
  # 3. Compare true and estimated weighting functions
  # ----------------------------------------------------------
  
  true_profiles <- true_weight_profiles(
    true_cutoff
  )
  
  true_weights <- true_profiles[[
    true_weighting
  ]]
  
  wm <- weight_metrics(
    estimated = estimated_weights,
    true = true_weights,
    drug_hr = true_hr
  )
  
  estimated_shape <- identify_weight_shape(
    estimated_weights,
    true_cutoff
  )
  
  # ----------------------------------------------------------
  # 4. Estimate HR using selected WCE model
  # ----------------------------------------------------------
  
  estimated_hr <- tryCatch({
    
    as.numeric(
      WCEopt::HR.WCE(
        grid$best_fit,
        vecnum = rep(1, selected_cutoff),
        vecdenom = rep(0, selected_cutoff)
      )
    )[1]
    
  }, error = function(e) NA_real_)
  
  # HR from WCE model fitted at true cutoff
  estimated_hr_true_cutoff <- tryCatch({
    
    as.numeric(
      WCEopt::HR.WCE(
        true_fit,
        vecnum = rep(1, true_cutoff),
        vecdenom = rep(0, true_cutoff)
      )
    )[1]
    
  }, error = function(e) NA_real_)
  
  # ----------------------------------------------------------
  # 5. Oracle Cox model using known true WCE
  # ----------------------------------------------------------
  
  oracle_fit <- tryCatch({
    
    survival::coxph(
      Surv(Start, Stop, Event) ~
        sex + age_c + true_wce,
      data = dat
    )
    
  }, error = function(e) NULL)
  
  if (!is.null(oracle_fit)) {
    
    oracle_beta <- coef(oracle_fit)["true_wce"]
    
    oracle_se <- sqrt(
      diag(vcov(oracle_fit))
    )["true_wce"]
    
    oracle_hr <- exp(oracle_beta)
    
    oracle_coverage <- (
      oracle_beta - 1.96 * oracle_se <= log(true_hr) &&
        oracle_beta + 1.96 * oracle_se >= log(true_hr)
    )
    
  } else {
    
    oracle_hr <- NA_real_
    oracle_se <- NA_real_
    oracle_coverage <- NA
  }
  
  # ----------------------------------------------------------
  # 6. Return all performance measures
  # ----------------------------------------------------------
  
  data.frame(
    
    true_cutoff = true_cutoff,
    
    selected_cutoff = selected_cutoff,
    
    cutoff_error = selected_cutoff - true_cutoff,
    
    cutoff_correct =
      selected_cutoff == true_cutoff,
    
    true_weighting = true_weighting,
    
    estimated_weighting = estimated_shape,
    
    shape_correct =
      estimated_shape == true_weighting,
    
    weight_RMSE = wm["RMSE"],
    
    weight_correlation = wm["Correlation"],
    
    weight_bias = wm["MeanBias"],
    
    true_hr = true_hr,
    
    estimated_hr = estimated_hr,
    
    estimated_hr_true_cutoff =
      estimated_hr_true_cutoff,
    
    hr_error = estimated_hr - true_hr,
    
    hr_bias_log = ifelse(
      estimated_hr > 0,
      log(estimated_hr / true_hr),
      NA_real_
    ),
    
    oracle_hr = oracle_hr,
    
    oracle_se = oracle_se,
    
    oracle_coverage = oracle_coverage,
    
    n_events = sum(dat$Event),
    
    n_subjects = length(unique(dat$Id))
  )
}

# 4. Run all five investigations over repeated simulations


# ============================================================
# Run complete simulation study
# ============================================================

run_full_simulation <- function(
    design = simulation_design,
    reps = 500,
    n = 500,
    max_time = 462,
    candidate_cutoffs = c(30, 60, 90, 180),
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
      "Scenario ", j,
      " of ", nrow(design)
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
      
      results[[k]] <- tryCatch({
        
        analyse_wce_replication(
          dat = dat,
          true_cutoff = s$cutoff,
          true_weighting = s$weighting,
          true_hr = s$drug_hr,
          candidate_cutoffs = candidate_cutoffs
        )
        
      }, error = function(e) {
        
        message(
          "FAILED: scenario = ", j,
          ", replicate = ", r,
          ": ", conditionMessage(e)
        )
        
        NULL
      })
      
    }
  }
  
  results <- Filter(
    Negate(is.null),
    results
  )
  
  do.call(rbind, results)
}


# ------------------------------------------------------------
# Test run
# ------------------------------------------------------------

results_test_fft <- run_full_simulation(
  reps = 10
)

results = results_test_fft
# Full study
# results <- run_full_simulation(reps = 500)


