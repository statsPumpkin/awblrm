test_that("adaptive weights match the hand calculation for the documented example", {
  w <- find_weight(obs_DLT = c(0, 0, 0, 1, 0, 0, 1, 0, 1) == 1,
                   obs_time = c(90, 45, 90, 35, 90, 75, 80, 90, 55),
                   cycle_time = 30, K = 3, cycle = c(-1, -1, -1, 2, -1, -1, 3, -1, 2))[, "weight"]
  # Dirichlet(1, 1, 1) updated with observed DLT cycles 2, 3, 2 gives p_hat = (1/6, 1/2, 1/3)
  p <- c(1, 3, 2) / 6
  expected <- c(1, p[1] + p[2] * 0.5, 1, 1, 1, p[1] + p[2] + p[3] * 0.5, 1, 1, 1)
  expect_equal(unname(w), expected, tolerance = 1e-10)
})

test_that("zero follow-up gives weight 0 without an error", {
  w <- find_weight(obs_DLT = FALSE, obs_time = 0, cycle_time = 30, K = 3, cycle = -1)
  expect_equal(unname(w[, "weight"]), 0)
})
