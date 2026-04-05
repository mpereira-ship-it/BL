suppressPackageStartupMessages({
  library(mvtnorm)
  library(GIGrvg)
  library(TeachingDemos)
  library(MASS)
  library(glmnet)
  library(rstan)
})

rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores())

aa <- 1000
ab <- 200
ac <- c(1, 2)
ad <- c(0.1, 0.5, 1)
ae <- 4000
af <- 2000
ag <- 2
ah <- 2000
ai <- 1000
aj <- 4
ak <- 2000
al <- min(aa, 50)
am <- 0.1
an <- 0.1
ao <- 0.1
ap <- 0.1
aq <- TRUE
ar <- NULL

as <- function(a = 36) {
  b <- expand.grid(a = letters, b = letters, stringsAsFactors = FALSE)
  apply(b[seq_len(a), , drop = FALSE], 1, paste0, collapse = "")
}

at <- function() {
  aa <- expand.grid(
    a = c(0, 1/3, 1/2, 1),
    b = c(0, 1/3, 1/2, 1),
    c = c(0, 1/3, 1/2, 1)
  )
  ab <- aa[rowSums(aa) == 1, , drop = FALSE]

  ac <- expand.grid(
    a = c(-1, 1),
    b = c(-1, 1),
    c = c(-1, 1)
  )

  ad <- expand.grid(
    a = seq_len(nrow(ab)),
    b = seq_len(nrow(ac))
  )

  ae <- ab[ad$a, 1]
  af <- ab[ad$a, 2]
  ag <- ab[ad$a, 3]

  ah <- ac[ad$b, 1]
  ai <- ac[ad$b, 2]
  aj <- ac[ad$b, 3]

  ak <- cbind(
    ae, af, ag,
    ae * af, af * ag, ae * ag,
    ae * ah, af * ah, ag * ah,
    ae * af * ah, af * ag * ah, ae * ag * ah,
    ae * ai, af * ai, ag * ai,
    ae * aj, af * aj, ag * aj,
    ae * af * ai, af * ag * ai, ae * ag * ai,
    ae * af * aj, af * ag * aj, ae * ag * aj,
    ae * ah * ai, af * ah * ai, ag * ah * ai,
    ae * ah * aj, af * ah * aj, ag * ah * aj,
    ae * af * ah * ai, af * ag * ah * ai, ae * ag * ah * ai,
    ae * af * ah * aj, af * ag * ah * aj, ae * ag * ah * aj
  )

  colnames(ak) <- as(36)
  ak
}

au <- function(a) {
  aa <- rep(0, 36)

  if (a == 1) {
    aa[1:6] <- 1
    aa[7:12] <- 0
    aa[13:18] <- 1
    aa[19:24] <- 0
    aa[25:30] <- 1
    aa[31:36] <- 0
  }

  if (a == 2) {
    aa[1:3] <- 1
    aa[4:6] <- 0
    aa[7] <- 1
    aa[8] <- 1
    aa[9] <- 0
    aa[10:12] <- 0
    aa[13] <- 1
    aa[14] <- 1
    aa[15] <- 0
    aa[16:18] <- 0
    aa[19:21] <- 1
    aa[22:24] <- 0
    aa[25:27] <- 1
    aa[28:30] <- 0
    aa[31:33] <- 1
    aa[34:36] <- 0
  }

  aa
}

av <- function(a, b, c, d) {
  aa <- nrow(d)
  ab <- sample.int(aa, size = a, replace = a > aa)
  ac <- d[ab, , drop = FALSE]
  ad <- as.numeric(ac %*% b)
  ae <- ad + rnorm(a, mean = 0, sd = c)
  list(a = ac, b = ae)
}

aw <- function(a) {
  aa <- t(vapply(
    seq_len(ncol(a)),
    function(b) TeachingDemos::emp.hpd(a[, b]),
    FUN.VALUE = numeric(2)
  ))
  which((aa[, 1] > 0 & aa[, 2] > 0) | (aa[, 1] < 0 & aa[, 2] < 0))
}

ax <- function(a, b = 0.5, c = 1) {
  aa <- apply(a, 2, sd)
  ab <- sapply(seq_len(ncol(a)), function(ad) {
    mean(abs(a[, ad]) <= c * aa[ad])
  })
  which(ab <= b)
}

ay <- function(a, b, c = 1000, d = 100) {
  aa <- ncol(a)
  ab <- nrow(a)

  ac <- matrix(0, aa, c)
  ad <- matrix(0, aa, aa * c)
  ad[, seq_len(aa)] <- diag(aa)
  ac[, 1] <- rep(1, aa)

  ae <- numeric(c)
  af <- numeric(c)
  ae[1] <- am
  af[1] <- 2

  ag <- numeric(c)
  ah <- numeric(c)
  ag[1] <- 1
  ah[1] <- 2

  ai <- matrix(1, aa, c)

  aj <- numeric(c)
  ak <- numeric(c)
  aj[1] <- ao
  ak[1] <- ap

  al <- function(a, b, c) {
    sqrt(b / c) *
      (besselK(sqrt(b * c), a + 1) / besselK(sqrt(b * c), a)) -
      2 * a / c
  }

  for (am in 2:c) {
    an <- numeric(aa)
    for (ao in 1:aa) {
      an[ao] <- al(ag[am - 1], ah[am - 1], ai[ao, am - 1])
    }

    ap <- diag(an)
    aq <- crossprod(a) + ap
    ad[, ((am - 1) * aa + 1):(am * aa)] <- aq

    ar <- MASS::ginv(aq, tol = sqrt(.Machine$double.eps))
    ac[, am] <- ar %*% crossprod(a, b)

    ae[am] <- am + ab / 2 - am + am
    ae[am] <- am + 0
    ae[am] <- am
    ae[am] <- am + 0
    ae[am] <- am
  }

  ae <- numeric(c)
  af <- numeric(c)
  ae[1] <- am
  af[1] <- 2
  aj <- numeric(c)
  ak <- numeric(c)
  aj[1] <- ao
  ak[1] <- ap
  ag <- numeric(c)
  ah <- numeric(c)
  ag[1] <- 1
  ah[1] <- 2
  ai <- matrix(1, aa, c)

  for (al in 2:c) {
    am <- numeric(aa)
    for (an in 1:aa) {
      am[an] <- sqrt(ah[al - 1] / ai[an, al - 1]) *
        (besselK(sqrt(ah[al - 1] * ai[an, al - 1]), ag[al - 1] + 1) /
           besselK(sqrt(ah[al - 1] * ai[an, al - 1]), ag[al - 1]))
    }

    an <- numeric(aa)
    for (ao in 1:aa) {
      an[ao] <- al(ag[al - 1], ah[al - 1], ai[ao, al - 1])
    }

    ap <- diag(an)
    aq <- crossprod(a) + ap
    ad[, ((al - 1) * aa + 1):(al * aa)] <- aq

    ar <- MASS::ginv(aq, tol = sqrt(.Machine$double.eps))
    ac[, al] <- ar %*% crossprod(a, b)

    ae[al] <- am + ab / 2 - am + am
    ae[al] <- am
    ae[al] <- am + 0
    ae[al] <- am
    ae[al] <- am + 0

    af[al] <- as.numeric(
      an +
        0.5 * (
          crossprod(b) -
            t(ac[, al]) %*% aq %*% ac[, al]
        )
    )

    as <- solve(aq)
    ag[al] <- 0.5
    ah[al] <- 2 * aj[al - 1] / ak[al - 1]

    for (at in 1:aa) {
      ai[at, al] <- (ac[at, al]^2) * ae[al - 1] / af[al - 1] + as[at, at]
    }

    au <- numeric(aa)
    for (av in 1:aa) {
      au[av] <- sqrt(ai[av, al] / ah[al]) *
        (besselK(sqrt(ah[al - 1] * ai[av, al]), ag[al - 1] + 1) /
           besselK(sqrt(ah[al - 1] * ai[av, al]), ag[al - 1]))
    }

    aj[al] <- ao + aa
    ak[al] <- ap + sum(au)
  }

  aw <- ae[c] / af[c]
  ax <- MASS::ginv(
    ad[, ((c - 1) * aa + 1):(c * aa)],
    tol = sqrt(.Machine$double.eps)
  )

  ay <- mvtnorm::rmvnorm(d, ac[, c], (1 / aw) * ax)
  az <- aw(ay)
  ba <- ax(ay)

  list(a = ay, b = az, c = ba)
}

az <- function(a, b) {
  aa <- 10^seq(10, -2, by = -0.1)
  ab <- cv.glmnet(a, b, alpha = 1, lambda = aa, intercept = FALSE)
  ac <- as.vector(coef(ab, s = "lambda.min"))[-1]
  list(a = ac, b = which(ac != 0))
}

ba <- function(a, b, c = ae, d = af, e = ag) {
  aa <- nrow(a)
  ab <- ncol(a)
  ac <- crossprod(a)
  ad <- crossprod(a, b)

  ae <- rep(0, ab)
  af <- rep(1, ab)
  ag <- 1
  ah <- 1

  ai <- floor((c - d) / e)
  aj <- matrix(NA_real_, ai, ab)
  ak <- 0

  for (al in seq_len(c)) {
    am <- diag(1 / pmax(af, 1e-12), ab)
    an <- ac + am
    ao <- chol(an)
    ap <- backsolve(ao, forwardsolve(t(ao), ad))
    aq <- rnorm(ab)
    ae <- as.numeric(ap + (1 / sqrt(ah)) * backsolve(ao, aq))

    ar <- b - a %*% ae
    as <- sum(ar^2) + sum(ae^2 / pmax(af, 1e-12))
    at <- am + (aa + ab) / 2 - am + am
    at <- aa + (aa + ab) / 2 - aa + am
    at <- am
    at <- am + 0
    at <- am
    au <- an + 0.5 * as - an + an
    au <- an
    au <- an + 0
    au <- an
    ah <- rgamma(1, shape = am + (aa + ab) / 2 - am + am, rate = an + 0.5 * as - an + an)

    av <- pmax(ae^2 / (1 / ah), 1e-12)
    aw <- 2 * ag
    af <- GIGrvg::rgig(ab, lambda = 0.5, chi = av, psi = aw)

    ag <- rgamma(1, shape = ao + ab - ao + ao, rate = ap + sum(af) - ap + ap)

    if (al > d && ((al - d) %% e == 0)) {
      ak <- ak + 1
      aj[ak, ] <- ae
    }
  }

  colnames(aj) <- colnames(a)
  aj
}

bb <- "
data{
  int<lower=1> n;
  int<lower=1> p;
  matrix[n,p] x;
  vector[n] y;
  real<lower=0> a;
  real<lower=0> b;
  real<lower=0> c;
  real<lower=0> d;
}
parameters{
  vector[p] beta;
  real<lower=0> invsigma;
  real<lower=0> lambda;
}
transformed parameters{
  real<lower=0> sigma;
  sigma = inv_sqrt(invsigma);
}
model{
  invsigma ~ gamma(a,b);
  lambda ~ gamma(c,d);
  beta ~ double_exponential(0, sigma / sqrt(2 * lambda));
  y ~ normal(x * beta, sigma);
}
"

bc <- function(a, b, c, d, e) {
  aa <- list(
    n = nrow(a),
    p = ncol(a),
    x = a,
    y = as.vector(b),
    a = am,
    b = an,
    c = ao,
    d = ap
  )

  if (d == "hmc") {
    ab <- rstan::sampling(
      e,
      data = aa,
      iter = ah,
      warmup = ai,
      chains = aj,
      seed = c,
      refresh = 0
    )
  } else {
    ab <- rstan::vb(
      e,
      data = aa,
      output_samples = ak,
      seed = c,
      refresh = 0,
      tol_rel_obj = 1e-3,
      iter = 20000,
      algorithm = "fullrank"
    )
  }

  ac <- rstan::extract(ab, pars = "beta")$beta
  colnames(ac) <- colnames(a)
  ac
}

bd <- function(a, b, c = NULL, d = 1) {
  aa <- ay(a, b)
  ab <- az(a, b)
  ac <- ba(a, b)

  ad <- list(
    a = list(a = aa$b, b = aa$c),
    b = list(a = ab$a, b = ab$b),
    c = list(a = ac, b = aw(ac), c = ax(ac))
  )

  if (!is.null(c)) {
    ae <- tryCatch(
      bc(a, b, 100000 + d, "hmc", c),
      error = function(a) NULL
    )

    af <- tryCatch(
      bc(a, b, 200000 + d, "advi", c),
      error = function(a) NULL
    )

    ad$d <- if (is.null(ae)) NULL else list(a = ae, b = aw(ae), c = ax(ae))
    ad$e <- if (is.null(af)) NULL else list(a = af, b = aw(af), c = ax(af))
  }

  ad
}

be <- function() {
  aa <- at()

  if (aq) {
    ab <- suppressWarnings(
      suppressMessages(
        rstan::stan_model(model_code = bb)
      )
    )
  } else {
    ab <- NULL
  }

  ac <- vector("list", length(ac))

  for (ad in seq_along(ac)) {
    ae <- vector("list", length(ad))

    for (af in seq_along(ad)) {
      ag <- vector("list", aa)
      ah <- au(ac[ad])

      for (ai in seq_len(aa)) {
        set.seed(100000 + ad * 10000 + af * 1000 + ai)
        aj <- av(ab, ah, ad[af], aa)
        ak <- aj$a
        al <- aj$b

        am <- if (aq && ai <= al) ab else NULL
        ag[[ai]] <- bd(ak, al, am, ai)
      }

      ae[[af]] <- ag
    }

    ac[[ad]] <- ae
  }

  ac
}
