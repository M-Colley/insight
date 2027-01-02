skip_on_cran()

skip_if_not_installed("glmmTMB")
skip_if_not_installed("MuMIn")
skip_if_not_installed("performance", minimum_version = "0.12.1")


# ==============================================================================
# neg-binomial1 zero-inflated mixed models, glmmTMB
# ==============================================================================

test_that("glmmTMB, Nbinom1 zero-inflated", {
  # dataset ---------------------------------
  data(Salamanders, package = "glmmTMB")

  # no random slopes
  m <- glmmTMB::glmmTMB(
    count ~ mined + spp + (1 | site),
    ziformula = ~mined,
    family = glmmTMB::nbinom1(),
    data = Salamanders
  )
  # MuMIn and performance fit different null models, so we use the same model
  m0 <- glmmTMB::glmmTMB(
    count ~ (1 | site),
    ziformula = ~1,
    family = glmmTMB::nbinom1(),
    data = Salamanders
  )
  out1 <- suppressWarnings(MuMIn::r.squaredGLMM(m, null = m0))
  out2 <- performance::r2_nakagawa(
    m,
    null_model = m0,
    model_component = "conditional",
    verbose = FALSE
  )
  # matches lognormal values
  expect_equal(out1[2, "R2m"], out2$R2_marginal, ignore_attr = TRUE, tolerance = 1e-4)
  expect_equal(out1[2, "R2c"], out2$R2_conditional, ignore_attr = TRUE, tolerance = 1e-4)

  # with random slopes
  m <- suppressWarnings(glmmTMB::glmmTMB(
    count ~ mined + spp + cover + (1 + cover | site),
    ziformula = ~mined,
    family = glmmTMB::nbinom1(),
    data = Salamanders
  ))
  m0 <- suppressWarnings(glmmTMB::glmmTMB(
    count ~ (1 + cover | site),
    ziformula = ~1,
    family = glmmTMB::nbinom1(),
    data = Salamanders
  ))
  out1 <- suppressWarnings(MuMIn::r.squaredGLMM(m, null = m0))
  out2 <- performance::r2_nakagawa(
    m,
    null_model = m0,
    tolerance = 1e-10,
    model_component = "conditional",
    verbose = FALSE
  )
  # matches lognormal values
  expect_equal(out1[2, "R2m"], out2$R2_marginal, ignore_attr = TRUE, tolerance = 1e-4)
  expect_equal(out1[2, "R2c"], out2$R2_conditional, ignore_attr = TRUE, tolerance = 1e-4)

  # no random slopes, sqrt
  m <- glmmTMB::glmmTMB(
    count ~ mined + spp + (1 | site),
    ziformula = ~mined,
    family = glmmTMB::nbinom1("sqrt"),
    data = Salamanders
  )
  out1 <- suppressWarnings(MuMIn::r.squaredGLMM(m))
  out2 <- performance::r2_nakagawa(m, model_component = "conditional", verbose = FALSE)
  # matches delta values
  expect_equal(out1[1, "R2m"], out2$R2_marginal, ignore_attr = TRUE, tolerance = 1e-4)
  expect_equal(out1[1, "R2c"], out2$R2_conditional, ignore_attr = TRUE, tolerance = 1e-4)
})


# ==============================================================================
# Validate against Nakagawa et al. 2017 paper!
test_that("glmmTMB, Nbinom1 zero-inflated", {
  data(Salamanders, package = "glmmTMB")
  glmmTMBr <- glmmTMB::glmmTMB(
    count ~ (1 | site),
    ziformula = ~1,
    family = glmmTMB::nbinom1(),
    data = Salamanders,
    REML = TRUE
  )
  glmmTMBf <- glmmTMB::glmmTMB(
    count ~ mined + spp + (1 | site),
    ziformula = ~mined,
    family = glmmTMB::nbinom1(),
    data = Salamanders,
    REML = TRUE
  )
  # Calculation based on Supplement 2 of Nakagawa et al. 2017
  VarF <- var(as.vector(get_modelmatrix(glmmTMBf) %*% glmmTMB::fixef(glmmTMBf)$cond))
  # this is "mu" in insight
  lambda <- as.numeric(exp(
    glmmTMB::fixef(glmmTMBr)$cond + 0.5 * (as.numeric(glmmTMB::VarCorr(glmmTMBr)$cond[1]))
  ))
  # this is "sig" in insight
  thetaF <- sigma(glmmTMBf) # note that theta is called alpha in glmmadmb
  # this is what ".variance_distributional()" returns
  # nbinom1 has the variance mu * (1 + sigma), which is the variance of
  # quasi-Poisson models in Nakagawa et al. 2017, with omega = 1 + sigma
  VarOdF <- (1 + thetaF) / lambda # the delta method
  VarOlF <- log(1 + (1 + thetaF) / lambda) # log-normal approximation
  VarOtF <- trigamma(lambda / (1 + thetaF)) # trigamma function

  # test message
  expect_message(
    performance::r2_nakagawa(
      glmmTMBf,
      null_model = glmmTMBr,
      model_component = "conditional"
    ),
    regex = "Zero-inflation part of"
  )

  # lognormal
  R2glmmM <- VarF / (VarF + sum(as.numeric(glmmTMB::VarCorr(glmmTMBf)$cond)) + VarOlF)
  R2glmmC <- (VarF + sum(as.numeric(glmmTMB::VarCorr(glmmTMBf)$cond))) /
    (VarF + sum(as.numeric(glmmTMB::VarCorr(glmmTMBf)$cond)) + VarOlF)
  out <- performance::r2_nakagawa(
    glmmTMBf,
    null_model = glmmTMBr,
    model_component = "conditional",
    verbose = FALSE
  )
  expect_equal(out$R2_conditional, R2glmmC, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(out$R2_marginal, R2glmmM, tolerance = 1e-4, ignore_attr = TRUE)

  # full model
  out <- performance::r2_nakagawa(glmmTMBf, null_model = glmmTMBr)
  expect_equal(out$R2_conditional, 0.6332335, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(out$R2_marginal, 0.5413112, tolerance = 1e-4, ignore_attr = TRUE)

  # delta
  R2glmmM <- VarF / (VarF + sum(as.numeric(glmmTMB::VarCorr(glmmTMBf)$cond)) + VarOdF)
  R2glmmC <- (VarF + sum(as.numeric(glmmTMB::VarCorr(glmmTMBf)$cond))) /
    (VarF + sum(as.numeric(glmmTMB::VarCorr(glmmTMBf)$cond)) + VarOdF)
  out <- performance::r2_nakagawa(
    glmmTMBf,
    null_model = glmmTMBr,
    approximation = "delta",
    verbose = FALSE,
    model_component = "conditional"
  )
  expect_equal(out$R2_conditional, R2glmmC, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(out$R2_marginal, R2glmmM, tolerance = 1e-4, ignore_attr = TRUE)

  # full model
  out <- performance::r2_nakagawa(
    glmmTMBf,
    null_model = glmmTMBr,
    approximation = "delta"
  )
  expect_equal(out$R2_conditional, 0.4975583, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(out$R2_marginal, 0.4253311, tolerance = 1e-4, ignore_attr = TRUE)

  # trigamma
  R2glmmM <- VarF / (VarF + sum(as.numeric(glmmTMB::VarCorr(glmmTMBf)$cond)) + VarOtF)
  R2glmmC <- (VarF + sum(as.numeric(glmmTMB::VarCorr(glmmTMBf)$cond))) /
    (VarF + sum(as.numeric(glmmTMB::VarCorr(glmmTMBf)$cond)) + VarOtF)
  out <- performance::r2_nakagawa(
    glmmTMBf,
    null_model = glmmTMBr,
    approximation = "trigamma",
    verbose = FALSE,
    model_component = "conditional"
  )
  expect_equal(out$R2_conditional, R2glmmC, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(out$R2_marginal, R2glmmM, tolerance = 1e-4, ignore_attr = TRUE)

  # full model
  out <- performance::r2_nakagawa(
    glmmTMBf,
    null_model = glmmTMBr,
    approximation = "trigamma"
  )
  expect_equal(out$R2_conditional, 0.3024594, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(out$R2_marginal, 0.2585534, tolerance = 1e-4, ignore_attr = TRUE)
})


test_that("glmmTMB, Nbinom12, zero-inflated", {
  # results are in line with other nbinom families
  skip_if_not_installed("glmmTMB", minimum_version = "1.1.10")
  data(Salamanders, package = "glmmTMB")
  m <- glmmTMB::glmmTMB(
    count ~ mined + spp + (1 | site),
    ziformula = ~mined,
    family = glmmTMB::nbinom12(),
    data = Salamanders,
    REML = TRUE
  )
  m0 <- glmmTMB::glmmTMB(
    count ~ (1 | site),
    ziformula = ~1,
    family = glmmTMB::nbinom12(),
    data = Salamanders,
    REML = TRUE
  )
  out <- performance::r2_nakagawa(m, null_model = m0)
  # mean and variance of the conditional distribution, and probability of the
  # zero-inflation part. psi is stored on the log scale
  mu <- exp(glmmTMB::fixef(m0)$cond[[1]] + 0.5 * glmmTMB::VarCorr(m0)$cond$site[1])
  v <- mu * (1 + sigma(m) + mu / exp(m$fit$par[["psi"]]))
  p <- stats::plogis(glmmTMB::fixef(m0)$zi[[1]])
  var_residual <- log1p((v / mu^2 + p) / (1 - p))
  var_fixed <- var(as.vector(get_modelmatrix(m) %*% glmmTMB::fixef(m)$cond))
  var_random <- glmmTMB::VarCorr(m)$cond$site[1]
  var_total <- var_fixed + var_random + var_residual
  expect_equal(
    out$R2_conditional,
    (var_fixed + var_random) / var_total,
    tolerance = 1e-4,
    ignore_attr = TRUE
  )
  expect_equal(
    out$R2_marginal,
    var_fixed / var_total,
    tolerance = 1e-4,
    ignore_attr = TRUE
  )
})
