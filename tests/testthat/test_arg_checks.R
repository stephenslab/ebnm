context("Argument checks")

n <- 1000
set.seed(1)
s <- rnorm(n, 1, 0.1)
x <- c(rnorm(n / 2, 0, 10 + s), rnorm(n / 2, 0, s))


test_that("g_init is valid", {
  g_init <- laplacemix(c(0.5, 0.5), c(0, 0), c(0, 1))
  expect_error(ebnm_point_normal(x, s, g_init = g_init))

  g_init <- normalmix(c(1/3, 1/3, 1/3), c(0, 0, 0), c(0, 1, 2))
  expect_error(ebnm_point_normal(x, s, g_init = g_init))

  g_init <- normalmix(c(0.5, 0.5), c(0, 0), c(1, 2))
  expect_error(ebnm_point_normal(x, s, g_init = g_init))

  g_init <- normalmix(c(0.5, 0.5), c(1, 1), c(0, 10))
  ebnm.res <- ebnm_point_normal(x, s, g_init = g_init)
  expect_error(ebnm_point_normal(x, s, g_init = g_init, mode = 2))
  expect_error(ebnm_point_normal(x, s, g_init = g_init, scale = 1))
})

test_that("Output names are reliable for column/row vector and named inputs", {
  x_vec <- c(1, 2, 3)
  x_col <- cbind(x_vec)
  colnames(x_col) <- "x"

  res_vec <- ebnm_point_exponential(x_vec, 1, output = ebnm_output_all())
  res_col <- ebnm_point_exponential(x_col, 1, output = ebnm_output_all())
  expect_identical(names(res_col$data), c("x", "s"))
  expect_identical(names(res_col$posterior), c("mean", "sd", "second_moment", "lfsr"))
  expect_equal(res_col$posterior, res_vec$posterior)

  x_named_col <- cbind(x_vec)
  colnames(x_named_col) <- "foo"
  rownames(x_named_col) <- c("obs1", "obs2", "obs3")
  s_col <- cbind(c(1, 1, 1))
  colnames(s_col) <- "bar"

  for (pf in c("point_normal", "point_laplace", "point_exponential", "normal",
               "normal_scale_mixture", "unimodal", "generalized_binary",
               "npmle", "deconvolver", "flat", "point_mass")) {
    s_arg <- if (pf == "deconvolver") 1 else s_col
    res <- if (pf == "point_mass") {
      ebnm(x_named_col, s_arg, prior_family = pf, mode = 0, output = ebnm_output_all())
    } else {
      ebnm(x_named_col, s_arg, prior_family = pf, output = ebnm_output_all())
    }
    expect_identical(names(res$data), c("x", "s"))
    expect_identical(names(res$posterior), c("mean", "sd", "second_moment", "lfsr"))
    expect_identical(rownames(res$data), c("obs1", "obs2", "obs3"))
    expect_identical(rownames(res$posterior), c("obs1", "obs2", "obs3"))
    expect_identical(colnames(res$posterior_sampler(2)), c("obs1", "obs2", "obs3"))
  }

  x_row <- rbind(x_vec)
  colnames(x_row) <- c("c1", "c2", "c3")
  res_row <- ebnm_point_exponential(x_row, 1, output = ebnm_output_all())
  expect_identical(names(res_row$data), c("x", "s"))
  expect_identical(names(res_row$posterior), c("mean", "sd", "second_moment", "lfsr"))
  expect_identical(rownames(res_row$data), c("c1", "c2", "c3"))
  expect_identical(rownames(res_row$posterior), c("c1", "c2", "c3"))

  x_dup <- c(a = 1, a = 2, b = 3)
  res_dup <- ebnm_point_exponential(x_dup, 1, output = ebnm_output_all())
  expect_identical(names(res_dup$data), c("x", "s"))
  expect_identical(names(res_dup$posterior), c("mean", "sd", "second_moment", "lfsr"))
  expect_identical(rownames(res_dup$data), c("1", "2", "3"))
  expect_identical(rownames(res_dup$posterior), c("1", "2", "3"))

  res_grp <- ebnm_group(x_named_col, s_col, group = c("A", "A", "B"),
                        output = ebnm_output_all())
  expect_identical(names(res_grp$data), c("x", "s", "group"))
  expect_identical(names(res_grp$posterior), c("mean", "sd", "second_moment", "lfsr"))
  expect_identical(rownames(res_grp$data), c("obs1", "obs2", "obs3"))
  expect_identical(rownames(res_grp$posterior), c("obs1", "obs2", "obs3"))

  expect_error(ebnm_point_exponential(matrix(1:6, nrow = 2), 1))
  expect_error(ebnm_point_exponential(1:6, matrix(1:6, nrow = 2)))
})
