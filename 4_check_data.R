
# Check the generated datasets
# four checks on each generated dataset

source("3_validate.R")
# Select a dataset
dat <- simulated_datasets[[1]]

# 1. Dataset dimensions
dim(dat)

# 2. Number of individuals
length(unique(dat$Id))

# 3. Event proportion
mean(
  tapply(dat$Event, dat$Id, max)
)

# 4. Follow-up distribution
summary(
  tapply(dat$Stop, dat$Id, max)
)

# 5. Dose distribution
summary(dat$dose)

# 6. True WCE distribution
summary(dat$true_wce)

# 7. Verify that WCE is calculated correctly
head(
  dat[, c(
    "Id", "Start", "Stop",
    "dose", "true_wce", "Event"
  )],
  20
)

