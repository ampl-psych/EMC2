test_that("group covariates and contrasts map to the intended subjects and parameters", {
  dat <- data.frame(subjects = factor(rep(1:4, each = 2)), S = factor(c("left", "right")),
                    R = factor(c("right", "left")), rt = c(.5, .7),
                    age = rep(c(-2, 0, 1, 3), each = 2),
                    group = factor(rep(c("A", "B", "B", "A"), each = 2)))
  des <- design(data = dat[, c("subjects", "S", "R", "rt")], model = DDM,
                formula = list(v ~ S, a ~ 1, t0 ~ 1), contrasts = list(S = contr.helmert),
                report_p_vector = FALSE)
  group <- group_design(list(v_S1 ~ age + group, a ~ age), dat, des,
                        contrasts = list(group = contr.bayes))
  emc <- make_emc(dat, des, group_design = group, n_chains = 1, compress = FALSE)
  matrices <- get_group_design(emc)
  expect_equal(unname(matrices$v_S1[, "v_S1_group1"]), c(-1, 1, 1, -1) / sqrt(2))
  expect_equal(unname(matrices$v_S1[, "v_S1_age"]), c(-2, 0, 1, 3))
  expect_equal(unname(matrices$a[, "a_age"]), c(-2, 0, 1, 3))
})
