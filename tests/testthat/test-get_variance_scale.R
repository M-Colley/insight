skip_on_cran()
skip_if_not_installed("lme4")

# proportion of the random effects variance, does not depend on the unit
var_ratio <- function(model, ...) {
  out <- suppressWarnings(get_variance(model, verbose = FALSE, ...))
  out$var.random / (out$var.random + out$var.residual)
}

# the models have no predictors, so they are their own null model. Returns the
# mean of the response and the random effects variance
null_mean <- function(model) {
  b <- lme4::fixef(model)
  b <- if (is.list(b)) b$cond[[1]] else b[[1]]
  v <- get_variance_random(model, verbose = FALSE)[[1]]
  link <- stats::family(model)$link
  switch(link, log = exp(b + 0.5 * v), sqrt = b^2 + v, stats::make.link(link)$linkinv(b))
}


test_that("get_variance, number of trials of binomial models", {
  set.seed(1)
  d <- expand.grid(ui = c("a", "b"), id = factor(1:24))
  d$n <- rep(c(30, 50), 24)
  d$hits <- rbinom(48, d$n, plogis(rnorm(24)[d$id]))
  d$misses <- d$n - d$hits
  m <- lme4::glmer(cbind(hits, misses) ~ ui + (1 | id), data = d, family = binomial())
  expected <- get_variance(m)
  # the mean number of trials is 40
  expect_equal(expected$var.residual, pi^2 / 3 / 40, tolerance = 1e-6)

  m <- lme4::glmer(cbind(hits, n - hits) ~ ui + (1 | id), data = d, family = binomial())
  expect_equal(get_variance(m), expected, tolerance = 1e-5)
  m <- lme4::glmer(hits / n ~ ui + (1 | id), data = d, family = binomial(), weights = n)
  expect_equal(get_variance(m), expected, tolerance = 1e-5)

  # weights of binary outcomes are not the number of trials
  d$y <- as.numeric(d$hits / d$n > 0.5)
  m <- suppressWarnings(
    lme4::glmer(y ~ ui + (1 | id), data = d, family = binomial(), weights = n)
  )
  expect_equal(get_variance_residual(m), pi^2 / 3, tolerance = 1e-6, ignore_attr = TRUE)
})


test_that("get_variance, weights of linear mixed models", {
  set.seed(1)
  d <- expand.grid(trial = 1:6, id = factor(1:20))
  d$w <- rep(1:3, 40)
  d$w100 <- 100 * d$w
  d$y <- rnorm(20)[d$id] + rnorm(120) / sqrt(d$w)
  m1 <- lme4::lmer(y ~ 1 + (1 | id), data = d, weights = w)
  m2 <- lme4::lmer(y ~ 1 + (1 | id), data = d, weights = w100)
  expect_equal(
    get_variance_residual(m1),
    mean(stats::sigma(m1)^2 / d$w),
    tolerance = 1e-6,
    ignore_attr = TRUE
  )
  # the unit of the weights does not change the model
  expect_equal(get_variance(m2), get_variance(m1), tolerance = 1e-4)

  skip_if_not_installed("nlme")
  m3 <- nlme::lme(
    y ~ 1,
    random = ~ 1 | id,
    data = d,
    weights = nlme::varFixed(~ I(1 / w))
  )
  expect_equal(get_variance_residual(m1), get_variance_residual(m3), tolerance = 1e-3)
})


test_that("get_variance, autoscaled predictors", {
  skip_if_not("autoscale" %in% names(formals(lme4::lmerControl)))
  data(sleepstudy, package = "lme4")
  set.seed(1)
  sleepstudy$age <- round(runif(18, 18, 70))[sleepstudy$Subject]
  scaled <- lme4::lmerControl(autoscale = TRUE)

  m1 <- lme4::lmer(Reaction ~ Days + age + (1 | Subject), data = sleepstudy)
  m2 <- lme4::lmer(
    Reaction ~ Days + age + (1 | Subject),
    data = sleepstudy,
    control = scaled
  )
  expect_equal(get_variance(m2), get_variance(m1), tolerance = 1e-4)
  expect_equal(
    get_df(m2, type = "kenward"),
    get_df(m1, type = "kenward"),
    tolerance = 1e-3
  )
  expect_equal(
    get_varcov(m2, vcov = "FPC", vcov_args = list(population_size = 1e4)),
    get_varcov(m1, vcov = "FPC", vcov_args = list(population_size = 1e4)),
    tolerance = 1e-3,
    ignore_attr = TRUE
  )

  # lme4 2.1.0 does not convert the coefficient of a single predictor
  m3 <- lme4::lmer(Reaction ~ Days + (1 | Subject), data = sleepstudy)
  m4 <- lme4::lmer(Reaction ~ Days + (1 | Subject), data = sleepstudy, control = scaled)
  expect_equal(get_variance(m4), get_variance(m3), tolerance = 1e-4)

  skip_if_not_installed("pbkrtest")
  expect_equal(
    get_varcov(m2, vcov = "kenward-roger"),
    get_varcov(m1, vcov = "kenward-roger"),
    tolerance = 1e-3,
    ignore_attr = TRUE
  )
})


test_that("get_variance, Gamma, inverse Gaussian and Gaussian with other links", {
  set.seed(29)
  d <- expand.grid(trial = 1:16, id = factor(1:40))
  d$ms <- rgamma(640, 8, 8 / (700 + 100 * rnorm(40)[d$id]))
  d$s <- d$ms / 1000
  fit <- function(formula, family, ...) {
    suppressMessages(suppressWarnings(lme4::glmer(
      formula,
      data = d,
      family = family,
      ...
    )))
  }

  # residual variance on the scale of the linear predictor. "v" is the variance
  # of the response, and "mu" its mean
  identity_link <- function(v, mu) v
  log_link <- function(v, mu) log1p(v / mu^2)
  inverse_link <- function(v, mu) v / mu^4
  models <- list(
    list(family = Gamma("identity"), power = 2, residual = identity_link),
    list(family = Gamma("inverse"), power = 2, residual = inverse_link),
    list(family = inverse.gaussian("identity"), power = 3, residual = identity_link),
    list(family = inverse.gaussian("log"), power = 3, residual = log_link),
    list(family = gaussian("log"), power = 0, residual = log_link)
  )
  for (i in models) {
    is_gaussian <- i$family$family == "gaussian"
    start <- function(x) if (is_gaussian) list(fixef = log(mean(x)), theta = 1)
    m1 <- fit(s ~ 1 + (1 | id), i$family, start = start(d$s))
    m2 <- fit(ms ~ 1 + (1 | id), i$family, start = start(d$ms))
    label <- paste(i$family$family, i$family$link)
    expect_equal(var_ratio(m1), var_ratio(m2), tolerance = 0.05, label = label)
    mu <- null_mean(m1)
    expect_equal(
      get_variance_residual(m1, verbose = FALSE)[[1]],
      i$residual(stats::sigma(m1)^2 * mu^i$power, mu),
      tolerance = 1e-5,
      label = label
    )
  }

  # approximations for the log link
  m <- fit(s ~ 1 + (1 | id), inverse.gaussian("log"))
  cv2 <- stats::sigma(m)^2 * null_mean(m)
  expect_equal(
    get_variance(m, approximation = "delta")$var.residual,
    cv2,
    tolerance = 1e-5
  )
  expect_equal(
    get_variance(m, approximation = "trigamma")$var.residual,
    trigamma(1 / cv2),
    tolerance = 1e-5
  )
})


test_that("get_variance, negative binomial families", {
  skip_if_not_installed("glmmTMB", minimum_version = "1.1.10")
  set.seed(1)
  d <- expand.grid(trial = 1:24, id = factor(1:40))
  d$count <- rnbinom(960, mu = exp(1 + 0.3 * rnorm(40)[d$id]), size = 3)
  for (link in c("log", "sqrt")) {
    for (family in c("nbinom1", "nbinom2", "nbinom12")) {
      m <- glmmTMB::glmmTMB(
        count ~ 1 + (1 | id),
        data = d,
        family = getExportedValue("glmmTMB", family)(link)
      )
      mu <- null_mean(m)
      v <- switch(
        family,
        nbinom1 = mu * (1 + stats::sigma(m)),
        nbinom2 = mu * (1 + mu / stats::sigma(m)),
        mu * (1 + stats::sigma(m) + mu / exp(m$fit$par[["psi"]]))
      )
      expect_equal(
        get_variance_residual(m)[[1]],
        if (link == "log") log1p(v / mu^2) else v / (4 * mu),
        tolerance = 1e-5,
        label = paste(family, link)
      )
    }
  }

  # without overdispersion, the results are close to those of the Poisson model
  d$count <- rpois(960, exp(1 + 0.3 * rnorm(40)[d$id]))
  for (link in c("log", "sqrt")) {
    m1 <- glmmTMB::glmmTMB(count ~ 1 + (1 | id), data = d, family = poisson(link))
    m2 <- suppressWarnings(
      glmmTMB::glmmTMB(count ~ 1 + (1 | id), data = d, family = glmmTMB::nbinom1(link))
    )
    expect_equal(var_ratio(m1), var_ratio(m2), tolerance = 0.1, label = link)
  }
})


test_that("get_variance, glmmPQL does not use the working weights", {
  skip_if_not_installed("MASS")
  skip_if_not_installed("nlme")
  set.seed(1)
  d <- expand.grid(trial = 1:24, id = factor(1:40))
  d$count <- rpois(960, exp(1 + 0.3 * rnorm(40)[d$id]))
  m1 <- MASS::glmmPQL(
    count ~ 1,
    random = ~ 1 | id,
    family = poisson(),
    data = d,
    verbose = FALSE
  )
  m2 <- lme4::glmer(count ~ 1 + (1 | id), data = d, family = poisson())
  expect_equal(
    suppressWarnings(get_variance_residual(m1, verbose = FALSE))[[1]],
    get_variance_residual(m2)[[1]],
    tolerance = 0.02
  )
})
