test_that("decision_rule copes with a current dose that has been eliminated", {
  set.seed(3)
  a <- rnorm(2000, -3, 0.2); b <- rep(1, 2000)
  d <- decision_rule(1:2, c(1, 1, 1, 2, 2, 2), current = 4, target = 0.25,
                     alpha = a, beta = b, mode = 1, od_control = 0.25)
  expect_true(d$next_dose %in% c(-1, 1, 2))
})

test_that("results() classifies the selected dose by its true DLT rate", {
  true <- rbind(1:5, c(.05, .16, .33, .40, .55))
  tab <- data.frame(dose = c(1, 1, 1, 2, 2, 2), obs_y = c(0, 0, 0, 0, 1, 0), cumu_arrival = 0, obs_time = 90)
  expect_equal(results(tab, true, 1, 0.25)$info$selection, "under")
  expect_equal(results(tab, true, 2, 0.25)$info$selection, "target")   # 0.16 is inside [0.16, 0.33)
  expect_equal(results(tab, true, 3, 0.25)$info$selection, "over")     # 0.33 counts as overdose
  expect_equal(results(tab, true, -1, 0.25)$info$selection, "none")
  tab$obs_y <- 0
  expect_no_error(results(tab, true, 2, 0.25))                          # trials without DLTs used to crash
})
