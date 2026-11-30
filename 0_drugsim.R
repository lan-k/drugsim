#Feature	                  Specification
#Individuals	              500
#Follow-up	                462 days
#Exposure	                Daily dose, 0–10
#Prescription duration	    7–35 days
#Intermission	            21–42 days, with variation
#Age	                      Mean 60, SD 10
#Sex	                      Binary, probability 0.5
#Event times	              Uniform over follow-up
#Censoring times	          Uniform over follow-up
#Expected event proportion	  Approximately 50%
#Replications	            500 per scenario


# ============================================================
# WCE SIMULATION USING PermAlgo
# ============================================================

rm(list=ls())


library(PermAlgo)
library(survival)



# ------------------------------------------------------------
# A. Generate prescription histories
# ------------------------------------------------------------

generate_dose_history <- function(m) {
  
  # First prescription
  start <- sample.int(m, 1)
  
  duration <- 7 + 7 * rpois(1, 3)
  dose <- round(runif(1, 0, 10), 1)
  
  x <- c(
    rep(0, start - 1),
    rep(dose, duration)
  )
  
  # Subsequent prescriptions and treatment interruptions
  while (length(x) < m) {
    
    intermission <- 21 + 7 * rpois(1, 3)
    duration <- 7 + 7 * rpois(1, 3)
    dose <- round(runif(1, 0, 10), 1)
    
    x <- c(
      x,
      rep(0, intermission),
      rep(dose, duration)
    )
  }
  
  x[seq_len(m)]
}


# ------------------------------------------------------------
# B. Define the true weighting function
# ------------------------------------------------------------

generate_weights <- function(cutoff,
                             type = c("constant",
                                      "linear",
                                      "exponential")) {
  
  type <- match.arg(type)
  
  lag <- 0:(cutoff - 1)
  
  w <- switch(
    type,
    
    constant = rep(1, cutoff),
    
    linear = seq(1, 0, length.out = cutoff),
    
    exponential = exp(-lag / 30)
  )
  
  # Normalise weights to sum to one
  w / sum(w)
}


# ------------------------------------------------------------
# C. Calculate daily weighted cumulative exposure
# ------------------------------------------------------------

calculate_wce <- function(dose, weights) {
  
  cutoff <- length(weights)
  
  # Pad exposure history with zeros before baseline
  padded <- c(
    rep(0, cutoff - 1),
    dose
  )
  
  # One-sided filter: current dose receives weight[1],
  # previous day's dose receives weight[2], etc.
  filtered <- stats::filter(
    padded,
    filter = weights,
    sides = 1
  )
  
  # Extract the values corresponding to actual follow-up
  as.numeric(
    filtered[cutoff:(cutoff + length(dose) - 1)]
  )
}


# ------------------------------------------------------------
# D. Main simulation function
# ------------------------------------------------------------

simulate_wce <- function(
    n = 500,
    max_time = 462,
    cutoff = 90,
    weighting = "constant",
    drug_hr = 1.05,
    sex_hr = 1.20,
    age_hr = 1.02,
    seed = 123
) {
  
  set.seed(seed)
  
  # ----------------------------------------------------------
  # 1. Baseline characteristics
  # ----------------------------------------------------------
  
  sex <- rbinom(n, 1, 0.5)
  
  age <- pmax(
    18,
    pmin(90, round(rnorm(n, 60, 10)))
  )
  
  age_c <- age - 60
  
  # ----------------------------------------------------------
  # 2. Generate daily drug exposure
  # ----------------------------------------------------------
  
  dose_mat <- t(
    vapply(
      seq_len(n),
      function(i) generate_dose_history(max_time),
      numeric(max_time)
    )
  )
  
  # ----------------------------------------------------------
  # 3. Generate true WCE
  # ----------------------------------------------------------
  
  weights <- generate_weights(
    cutoff = cutoff,
    type = weighting
  )
  
  wce_mat <- t(
    vapply(
      seq_len(n),
      function(i) calculate_wce(
        dose_mat[i, ],
        weights
      ),
      numeric(max_time)
    )
  )
  
  # ----------------------------------------------------------
  # 4. Construct PermAlgo covariate matrix
  # ----------------------------------------------------------
  
  # Keep raw dose in the matrix with beta = 0.
  # Event generation depends on true_wce, not current dose.
  
  Xmat <- cbind(
    sex = rep(sex, each = max_time),
    age_c = rep(age_c, each = max_time),
    true_wce = as.vector(t(wce_mat)),
    dose = as.vector(t(dose_mat))
  )
  
  # ----------------------------------------------------------
  # 5. Generate potential event and censoring times
  # ----------------------------------------------------------
  
  # Uniform distributions give approximately 50% events
  # when both distributions have the same range.
  
  eventRandom <- sample.int(
    max_time, n, replace = TRUE
  )
  
  censorRandom <- sample.int(
    max_time, n, replace = TRUE
  )
  
  # ----------------------------------------------------------
  # 6. Generate survival data using PermAlgo
  # ----------------------------------------------------------
  
  betas <- c(
    log(sex_hr),
    log(age_hr),
    log(drug_hr),
    0
  )
  
  simulated <- PermAlgo::permalgorithm(
    numSubjects = n,
    maxTime = max_time,
    Xmat = Xmat,
    XmatNames = colnames(Xmat),
    eventRandom = eventRandom,
    censorRandom = censorRandom,
    betas = betas,
    groupByD = FALSE
  )
  
  # ----------------------------------------------------------
  # 7. Prepare final dataset
  # ----------------------------------------------------------
  
  simulated <- as.data.frame(simulated)
  
  simulated$age <- simulated$age_c + 60
  
  # Add true simulation parameters
  simulated$true_cutoff <- cutoff
  simulated$true_weighting <- weighting
  simulated$true_drug_hr <- drug_hr
  
  simulated <- simulated[
    order(simulated$Id, simulated$Start),
  ]
  
  rownames(simulated) <- NULL
  
  # Store parameters and weights for reproducibility
  attr(simulated, "weights") <- weights
  
  attr(simulated, "simulation_parameters") <- list(
    n = n,
    max_time = max_time,
    cutoff = cutoff,
    weighting = weighting,
    drug_hr = drug_hr,
    sex_hr = sex_hr,
    age_hr = age_hr,
    seed = seed
  )
  
  simulated
}
