test_that("prediction selects complete joint draws before mapping", {
  fixed <- array(seq_len(12), c(2, 3, 2))
  effects <- array(seq_len(24) + 100, c(2, 3, 4))
  covariance <- array(seq_len(18) + 200, c(2, 3, 3))
  fit <- list(draws = list(fixed = fixed, effects = effects, covariance = covariance))
  set.seed(14)
  selected <- EMC2:::.joint_draws(fit, 9)
  for (i in seq_len(9)) {
    chain <- selected$indices$.chain[i]
    iteration <- selected$indices$.iteration[i]
    for (name in names(fit$draws))
      expect_identical(selected$fit$draws[[name]][1, i, ], fit$draws[[name]][chain, iteration, ])
  }
  mapped <- EMC2:::.as_draws_array(list(all = effects))
  expect_identical(as.numeric(mapped[2, 1, ]), as.numeric(effects[1, 2, ]))
})
