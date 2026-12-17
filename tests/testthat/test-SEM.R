test_that("SEM row constraints follow the fitted joint design order", {
  dat <- droplevels(forstmann[forstmann$subjects %in% unique(forstmann$subjects)[1:3], ])
  des <- design(data = dat, model = LNR, matchfun = function(d) d$S == d$lR,
                formula = list(m ~ lM, s ~ 1, t0 ~ 1), report_p_vector = FALSE)
  designs_fitted <- list(taskA = des, taskB = des)
  designs_sem <- designs_fitted[c("taskB", "taskA")]

  sem_settings <- make_sem_structure(data = dat, design = designs_sem,
                                     lambda_specs = list(F1 = c("taskA|m", "taskB|m")))

  SEM <- make_emc(list(taskA = dat, taskB = dat), designs_fitted, type = "SEM",
                  sem_settings = sem_settings, n_chains = 1, compress = FALSE)

  Lambda_mat <- SEM[[1]]$sem_settings$Lambda_mat
  expect_identical(rownames(Lambda_mat), SEM[[1]]$par_names)
  # The loadings named in lambda_specs must remain the free/fixed ones after alignment
  expect_equal(Lambda_mat["taskA|m", "F1"], 1)
  expect_equal(Lambda_mat["taskB|m", "F1"], Inf)
  expect_true(all(Lambda_mat[setdiff(rownames(Lambda_mat), c("taskA|m","taskB|m")), "F1"] == 0))
})

test_that("constraint matrices fix finite loadings and preserve free entries", {
  draws <- array(seq_len(48) / 10, c(4, 4, 3))
  for (mask in list(matrix(c(1, 1, 0, 0), 4), matrix(c(1, Inf, 0, Inf), 4),
                    ifelse(outer(1:4, 1:4, pmax) <= 2, Inf, 0))) {
    input <- draws[, seq_len(ncol(mask)), , drop = FALSE]
    expected <- input
    fixed <- rep(is.finite(mask), dim(input)[3])
    expected[fixed] <- mask[is.finite(mask)]
    expect_equal(constrain_lambda(input, mask), expected)
  }
})
