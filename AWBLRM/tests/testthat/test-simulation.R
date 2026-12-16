test_that("generate() produces valid patients with the right DLT rate", {
  set.seed(1)
  g <- do.call(rbind, lapply(1:500, function(i)
    generate(i, 6, 2, 0.3, 3, c(.25, .25, .5), 30, 1, fixed = FALSE, cumu_days = 0, dropout = TRUE)$info))
  expect_true(all(g$obs_time <= 90))
  expect_true(all(g$obs_y <= g$y))
  expect_true(all(g$weight >= 0 & g$weight <= 1))
  expect_true(all(g$weight[g$obs_y == 1] == 1))
  expect_lt(abs(mean(g$y) - 0.3), 4 * sqrt(0.3 * 0.7 / nrow(g)))
})

test_that("cohorts of size 1 work", {
  g <- generate(1, 1, 1, 0.3, 3, c(.25, .25, .5), 30, 1, fixed = FALSE, cumu_days = 0, dropout = TRUE)$info
  expect_equal(nrow(g), 1)
})

test_that("update() never credits future follow-up, and the final update reveals every DLT", {
  set.seed(2)
  for (r in 1:200) {
    c1  <- generate(1, 3, 1, 0.5, 3, c(.25, .25, .5), 30, 1, fixed = TRUE, cumu_days = 0, dropout = TRUE)
    c2  <- generate(2, 3, 2, 0.5, 3, c(.25, .25, .5), 30, 1, fixed = TRUE, cumu_days = c1$cumu_days, dropout = TRUE)
    tab <- update(rbind(c1$info, c2$info), c2$cumu_days, 3, 30, final = FALSE)
    expect_true(all(tab$obs_time <= pmin(c2$cumu_days - tab$cumu_arrival, 90) + 1e-9))
    fin <- update(tab, c2$cumu_days, 3, 30, final = TRUE)
    expect_true(all(fin$obs_y[fin$drop == 0] == fin$y[fin$drop == 0]))
  }
})
