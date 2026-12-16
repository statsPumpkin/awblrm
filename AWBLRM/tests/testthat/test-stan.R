# Slower tests that run Stan. Expected values come from an independent Monte Carlo calculation
# of the same posterior (no MCMC);
example_dose <- function(mode, target, od_control) {
  decision.dose(dose_levels = 1:5, max_cycle = 3, cycle_time = 30, mode = mode, target = target,
                od_control = od_control, cohort = c(1, 1, 1, 2, 2, 2, 3, 3, 3),
                dlt = c(0, 0, 0, 1, 0, 0, 1, 0, 1), dose = c(1, 1, 1, 2, 2, 2, 2, 2, 2),
                dlt_cycle = c(-1, -1, -1, 2, -1, -1, 3, -1, 2),
                obs_time = c(90, 45, 90, 35, 90, 75, 80, 90, 55))
}

test_that("posterior agrees with an independent calculation on the documented example", {
  skip_on_cran()
  set.seed(4)
  res <- example_dose(mode = 1, target = 0.25, od_control = 0.25)
  expect_equal(res$decision, 1)
  expect_equal(unname(res$information["Prob Overdose", ]), c(0.228, 0.573, 0.841, 0.920, 0.953), tolerance = 0.03)
})

test_that("mode 3 runs and reports interval probabilities", {
  skip_on_cran()
  set.seed(5)
  res <- example_dose(mode = 3, target = c(0.16, 0.33), od_control = 0.25)
  expect_true(all(c("Target Probability", "Prob Overdose") %in% rownames(res$information)))
})

test_that("no dose passes a very strict overdose limit, so the tool stops", {
  skip_on_cran()
  set.seed(6)
  expect_match(as.character(example_dose(mode = 1, target = 0.25, od_control = 0.001)), "too toxic")
})
