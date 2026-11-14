# Generates the vitamineD dataset. Run from the package root; writes data/vitamineD.rda.
# The seed gives Nelson-Aalen estimates close to those of the trial. Among such seeds, it was
# chosen so that the delayed-effect test rejects and the classical log-rank test does not, as in VITAL.
source("data-raw/vitamineD_dgp.R")

vitamineD <- simulate_vitamineD(seed = 155)

print(table(vitamineD$arm, vitamineD$status))
print(summary(vitamineD$time))

usethis::use_data(vitamineD, overwrite = TRUE)
