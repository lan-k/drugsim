# Generate one dataset
dat <- simulate_wce(
  n = 500,
  max_time = 462,
  cutoff = 90,
  weighting = "linear",
  drug_hr = 1.05,
  seed = 123
)

# Check the data structure
str(dat)

# Check the WCE input requirements
WCE::checkWCE(
  data = dat,
  id = "Id",
  event = "Event",
  start = "Start",
  stop = "Stop",
  expos = "dose"
)

# Fit the cutoff grid
grid <- fit_wce_grid(dat)

# Inspect model selection
grid$scores

# Inspect selected model
grid$best_cutoff
grid$best_nknots

# Inspect estimated weighting function
head(grid$best_weights)



names(dat)

# Check that true WCE is present
stopifnot("true_wce" %in% names(dat))

# Check for missing values
colSums(is.na(dat[, c(
  "Id", "Event", "Start", "Stop",
  "dose", "true_wce", "age_c", "sex"
)]))

# Check number of events
sum(dat$Event)

# Check number of subjects
length(unique(dat$Id))



##test simulation

test_design <- data.frame(
  cutoff = c(30, 90, 180),
  weighting = c(
    "constant",
    "linear",
    "exponential"
  ),
  drug_hr = c(1.05, 1.05, 1.05)
)

test_results <- run_full_simulation(
  design = test_design,
  reps = 2,
  n = 500,
  max_time = 462
)

test_results
