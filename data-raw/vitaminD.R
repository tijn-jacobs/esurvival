# Generates the vitaminD dataset. Run from the package root; writes data/vitaminD.rda.
# The seed gives Nelson-Aalen estimates close to those of the trial. Among such seeds, it was
# chosen so that the delayed-effect test rejects and the classical log-rank test does not, as in VITAL.
source("data-raw/vitaminD_dgp.R")

vitaminD <- simulate_vitaminD(seed = 155)

print(table(vitaminD$arm, vitaminD$status))
print(summary(vitaminD$time))

usethis::use_data(vitaminD, overwrite = TRUE)
