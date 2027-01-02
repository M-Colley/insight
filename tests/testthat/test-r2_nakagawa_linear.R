skip_on_cran()

skip_if_not_installed("glmmTMB")
skip_if_not_installed("MuMIn")
skip_if_not_installed("lme4")
skip_if_not_installed("performance", minimum_version = "0.12.1")


# ==============================================================================
# linear mixed models, glmmTMB ----
# ==============================================================================

# R2 of Gaussian models with other links than the identity link. `MuMIn` uses
# `sigma(m)^2`, the residual variance of the response, although the variances of
# fixed and random effects refer to the linear predictor.
r2_link_scale <- function(m, m0) {
  var_fixed <- get_variance_fixed(m, verbose = FALSE)
  var_random <- get_variance_random(m, verbose = FALSE)
  eta <- glmmTMB::fixef(m0)$cond[[1]]
  if (stats::family(m)$link == "log") {
    mu <- exp(eta + 0.5 * get_variance_random(m0, verbose = FALSE))
    var_residual <- log1p(stats::sigma(m)^2 / mu^2)
  } else {
    # derivative of the inverse link, 1 / eta
    var_residual <- stats::sigma(m)^2 * eta^4
  }
  var_total <- var_fixed + var_random + var_residual
  list(
    marginal = var_fixed / var_total,
    conditional = (var_fixed + var_random) / var_total
  )
}


test_that("glmmTMB, linear", {
  data(sleepstudy, package = "lme4")

  # no random effects
  m1 <- glmmTMB::glmmTMB(Reaction ~ Days, data = sleepstudy)
  m2 <- lm(Reaction ~ Days, data = sleepstudy)
  out1 <- performance::r2(m1)
  out2 <- performance::r2(m2)
  expect_equal(out1$R2, out2$R2, tolerance = 1e-4)
  expect_equal(out1$R2_adjusted, out2$R2_adjusted, tolerance = 1e-1)

  # linear, no random slope
  m <- glmmTMB::glmmTMB(Reaction ~ Days + (1 | Subject), data = sleepstudy)
  out1 <- suppressWarnings(MuMIn::r.squaredGLMM(m))
  out2 <- performance::r2_nakagawa(m)
  expect_equal(out1[, "R2m"], out2$R2_marginal, ignore_attr = TRUE, tolerance = 1e-4)
  expect_equal(out1[, "R2c"], out2$R2_conditional, ignore_attr = TRUE, tolerance = 1e-4)

  # linear, no random slope, inverse
  m <- suppressWarnings(glmmTMB::glmmTMB(
    Reaction ~ Days + (1 | Subject),
    data = sleepstudy,
    family = gaussian("inverse")
  ))
  m0 <- suppressWarnings(stats::update(m, . ~ . - Days))
  out1 <- r2_link_scale(m, m0)
  out2 <- suppressWarnings(performance::r2_nakagawa(m, null_model = m0))
  expect_equal(out2$R2_marginal, out1$marginal, ignore_attr = TRUE, tolerance = 1e-4)
  expect_equal(
    out2$R2_conditional,
    out1$conditional,
    ignore_attr = TRUE,
    tolerance = 1e-4
  )

  # linear, with random slope
  m <- glmmTMB::glmmTMB(Reaction ~ Days + (1 + Days | Subject), data = sleepstudy)
  out1 <- suppressWarnings(MuMIn::r.squaredGLMM(m))
  out2 <- performance::r2_nakagawa(m)
  expect_equal(out1[, "R2m"], out2$R2_marginal, ignore_attr = TRUE, tolerance = 1e-4)
  expect_equal(out1[, "R2c"], out2$R2_conditional, ignore_attr = TRUE, tolerance = 1e-4)

  # linear, random slope, inverse
  m <- suppressWarnings(glmmTMB::glmmTMB(
    Reaction ~ Days + (1 + Days | Subject),
    data = sleepstudy,
    family = gaussian("inverse")
  ))
  m0 <- suppressWarnings(stats::update(m, . ~ . - Days))
  out1 <- r2_link_scale(m, m0)
  out2 <- suppressWarnings(performance::r2_nakagawa(m, null_model = m0))
  expect_equal(out2$R2_marginal, out1$marginal, ignore_attr = TRUE, tolerance = 1e-4)
  expect_equal(
    out2$R2_conditional,
    out1$conditional,
    ignore_attr = TRUE,
    tolerance = 1e-4
  )

  # linear, random slope, log
  m <- glmmTMB::glmmTMB(
    Reaction ~ Days + (1 + Days | Subject),
    data = sleepstudy,
    family = gaussian("log")
  )
  m0 <- suppressWarnings(stats::update(m, . ~ . - Days))
  out1 <- r2_link_scale(m, m0)
  out2 <- suppressWarnings(performance::r2_nakagawa(m, null_model = m0))
  expect_equal(out2$R2_marginal, out1$marginal, ignore_attr = TRUE, tolerance = 1e-4)
  expect_equal(
    out2$R2_conditional,
    out1$conditional,
    ignore_attr = TRUE,
    tolerance = 1e-4
  )
})


# ==============================================================================
# linear mixed models, lme4 ----
# ==============================================================================

test_that("lme4, linear", {
  data(sleepstudy, package = "lme4")

  # linear, no random slope
  m <- lme4::lmer(Reaction ~ Days + (1 | Subject), data = sleepstudy)
  out1 <- suppressWarnings(MuMIn::r.squaredGLMM(m))
  out2 <- performance::r2_nakagawa(m)
  expect_equal(out1[, "R2m"], out2$R2_marginal, ignore_attr = TRUE, tolerance = 1e-4)
  expect_equal(out1[, "R2c"], out2$R2_conditional, ignore_attr = TRUE, tolerance = 1e-4)

  # linear, with random slope
  m <- lme4::lmer(Reaction ~ Days + (1 + Days | Subject), data = sleepstudy)
  out1 <- suppressWarnings(MuMIn::r.squaredGLMM(m))
  out2 <- performance::r2_nakagawa(m)
  expect_equal(out1[, "R2m"], out2$R2_marginal, ignore_attr = TRUE, tolerance = 1e-4)
  expect_equal(out1[, "R2c"], out2$R2_conditional, ignore_attr = TRUE, tolerance = 1e-4)
})
