skip_if_not_installed("mgcv")

test_that("get_statistic() names the statistic of each GAM term", {
  m <- mgcv::gam(mpg ~ s(wt) + cyl, data = mtcars)
  out <- get_statistic(m)
  expect_identical(
    attr(out, "statistic_type"),
    c("(Intercept)" = "t", cyl = "t", "s(wt)" = "F")
  )
  expect_identical(names(attr(out, "statistic_type")), out$Parameter)

  m <- mgcv::gam(am ~ s(wt) + cyl, data = mtcars, family = binomial())
  expect_identical(
    unname(attr(get_statistic(m), "statistic_type")),
    c("z", "z", "Chi2")
  )

  # models without smooth terms
  m <- mgcv::gam(mpg ~ cyl, data = mtcars)
  expect_identical(
    unname(attr(get_statistic(m), "statistic_type")),
    c("t", "t")
  )
})
