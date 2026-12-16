
## Companion script for the paper "The wrapped Student's t distribution
## with odd degrees of freedom". Run from student/: the figures go to img/,
## the LaTeX tables and macros to the console, and the results of the
## time-consuming blocks to tmp/*.RData, loaded by the blocks that use them

## Functions
{

## Closed forms for odd degrees of freedom
{

## Coefficients and polynomials
{

# Coefficients b_{m,j} of the polynomial P_m in the odd-df t characteristic
# function, a = sqrt(nu) * s (Section 2.1)
b_mj <- function(m, j, log = FALSE) {

  lb <- j * log(2) + lfactorial(m) + lfactorial(2 * m - j) -
    lfactorial(2 * m) - lfactorial(m - j) - lfactorial(j)
  return(switch(log + 1, exp(lb), lb))

}

# Polynomial P_m(z) = sum_j b_{m,j} z^j
P_m <- function(z, m) {

  j <- 0:m
  drop(outer(z, j, "^") %*% b_mj(m, j))

}

# Density coefficients b_{m,j} a^j, j = 0, ..., m
c_mj <- function(a, m, log = FALSE) {

  lc <- b_mj(m = m, j = 0:m, log = TRUE) + (0:m) * log(a)
  return(switch(log + 1, exp(lc), lc))

}

# Coefficient vectors (constant term first) of the Eulerian polynomials
# A_1, ..., A_jmax, by the recurrence displayed after eq:LP
eulerian <- function(j_max) {

  A <- vector("list", j_max)
  A[[1]] <- 1
  for (j in seq_len(j_max)[-1]) {

    k <- 0:(j - 1)
    A[[j]] <- (k + 1) * c(A[[j - 1]], 0) + (j - k) * c(0, A[[j - 1]])

  }
  A

}

# Evaluate a polynomial with coefficients coef (constant term first) at z
horner <- function(z, coef) {

  out <- rep(coef[length(coef)], length(z))
  for (k in rev(seq_len(length(coef) - 1))) out <- out * z + coef[k]
  out

}

# Stable 1 - z for z = r * exp(-1i * u), r = exp(-a), avoiding the
# cancellation in 1 - 2 * r * cos(u) + r^2 as r -> 1, u -> 0 (Remark 1)
one_minus_z <- function(u, a) {

  r <- exp(-a)
  complex(real = -expm1(-a) + 2 * r * sin(u / 2)^2, imaginary = r * sin(u))

}

}

## Operator images
{

# Operator images L_r^j P_r(u), j = 0, ..., j_max, of the Poisson kernel
# (Proposition 2); returns a length(u) x (j_max + 1) matrix
poisson_im <- function(u, a, j_max) {

  r <- exp(-a)
  z <- complex(real = r * cos(u), imaginary = -r * sin(u))
  one_z <- one_minus_z(u = u, a = a)
  w <- 1 / one_z
  A <- eulerian(max(j_max, 1))
  out <- matrix(0, nrow = length(u), ncol = j_max + 1)

  # The j = 0 image as (1 - r^2) / D, not as 1 + 2 * Re{z / (1 - z)}: that
  # cancellation costs log10(4 / a) relative digits at the antimode
  out[, 1] <- -expm1(-2 * a) / Mod(one_z)^2
  wpow <- w * w
  for (j in seq_len(j_max)) {

    out[, j + 1] <- 2 * Re(z * horner(z, A[[j]]) * wpow)
    wpow <- wpow * w

  }
  out

}

# Operator images L_r^j Q_r(u), j = 0, ..., j_max, of the Poisson kernel
# antiderivative Q_r(u) = u + 2 * Im log(1 - z) (Proposition 2)
antider_im <- function(u, a, j_max) {

  r <- exp(-a)
  z <- complex(real = r * cos(u), imaginary = -r * sin(u))
  one_z <- one_minus_z(u = u, a = a)
  w <- 1 / one_z
  out <- matrix(0, nrow = length(u), ncol = j_max + 1)
  out[, 1] <- u + 2 * atan2(Im(one_z), Re(one_z))
  if (j_max >= 1) {

    A <- eulerian(max(j_max - 1, 1))
    wpow <- w
    for (j in seq_len(j_max)) {

      Ajm1 <- if (j == 1) 1 else horner(z, A[[j - 1]])
      out[, j + 1] <- -2 * Im(z * Ajm1 * wpow)
      wpow <- wpow * w

    }

  }
  out

}

}

## Distribution
{

# Closed-form density, odd df nu = 2 * m + 1 (Propositions 1 and 2)
dwt_odd <- function(theta, mu = 0, s = 1, m = 0, log = FALSE) {

  a <- sqrt(2 * m + 1) * s
  f <- drop(poisson_im(theta - mu, a = a, j_max = m) %*%
              c_mj(a = a, m = m)) / (2 * pi)
  return(switch(log + 1, f, log(f)))

}

# Closed-form cdf, anchored at 0 (Proposition 3)
pwt_odd <- function(theta, mu = 0, s = 1, m = 0) {

  a <- sqrt(2 * m + 1) * s
  cj <- c_mj(a = a, m = m)
  (drop(antider_im(theta - mu, a = a, j_max = m) %*% cj) -
     drop(antider_im(-mu, a = a, j_max = m) %*% cj)) / (2 * pi)

}

# Quantile function by monotone inversion of pwt_odd(); theta in [0, 2 * pi)
qwt_odd <- function(p, mu = 0, s = 1, m = 0, tol = .Machine$double.eps^0.75) {

  sapply(p, function(pi_) {

    uniroot(function(th) pwt_odd(th, mu = mu, s = s, m = m) - pi_,
            interval = c(0, 2 * pi), tol = tol)$root %% (2 * pi)

  })

}

# Exact simulation by wrapping the linear location-scale t
rwt_odd <- function(n, mu = 0, s = 1, m = 0) {

  (mu + s * rt(n, df = 2 * m + 1)) %% (2 * pi)

}

}

## Moments and shape
{

# Trigonometric moments E[exp(i * p * Theta)]
mwt_odd <- function(p, mu = 0, s = 1, m = 0) {

  a <- sqrt(2 * m + 1) * s
  exp(1i * p * mu) * exp(-a * abs(p)) * P_m(a * abs(p), m = m)

}

# Population mean resultant length, strictly decreasing in s (Lemma 1)
rho_wt_odd <- function(s, m) {

  a <- sqrt(2 * m + 1) * s
  exp(-a) * P_m(a, m = m)

}

# Invert scale from rho
s_from_rho_odd <- function(rho, m) {

  a <- uniroot(function(a) exp(-a) * P_m(a, m = m) - rho,
               interval = c(1e-12, 400), tol = 1e-12)$root
  a / sqrt(2 * m + 1)

}

# Circular kurtosis
kurt_wt_odd <- function(s, m) {

  rho1 <- rho_wt_odd(s, m)
  a <- sqrt(2 * m + 1) * s
  rho2 <- exp(-2 * a) * P_m(2 * a, m = m)
  (rho2 - rho1^4) / (1 - rho1)^2

}

# Poisson-kernel-power weights w_k (Corollary 2), by expanding the density
# in powers of D at m + 1 evaluation points
weights_wt_odd <- function(m, s) {

  a <- sqrt(2 * m + 1) * s
  r <- exp(-a)
  th <- seq(0.3, pi - 0.3, length.out = m + 1)
  D <- 1 - 2 * r * cos(th) + r^2
  v <- solve(outer(D, -(1:(m + 1)), "^"),
             2 * pi * dwt_odd(th, mu = 0, s = s, m = m))
  Z <- sapply(1:(m + 1), function(n) {

    2 * pi * (1 - r^2)^(1 - 2 * n) *
      sum(choose(n - 1, 0:(n - 1))^2 * r^(2 * (0:(n - 1))))

  })
  v * Z / (2 * pi)

}

}

}

## Reference implementations (benchmarks and cross-checks)
{

## Wrapped t by direct wrapping
{

# Brute-force wrapped t density by direct wrapping (Section 1): the
# 2 * K + 1 windings k = -K, ..., K, chunked to keep the matrix under 5e6
dwt_wrap <- function(theta, mu = 0, s = 1, m = 0, K = 1e3,
                     chunk = ceiling(5e6 / (2 * K + 1))) {

  twopik <- 2 * pi * (-K:K)
  out <- numeric(length(theta))
  for (i0 in seq(1, length(theta), by = chunk)) {

    i <- i0:min(i0 + chunk - 1, length(theta))
    out[i] <- rowSums(dt(outer(theta[i] - mu, twopik, "+") / s,
                         df = 2 * m + 1))

  }
  out / s

}

}

## Continuous degrees of freedom
{

# Continuous-nu wrapped t density via the Bessel-form Fourier coefficients
# (Hurst, 1995); besselK() loses the scaled recursion above nu ~ 100
dwt_cont <- function(theta, mu = 0, s = 1, nu = 1, K = 400) {

  a <- sqrt(nu) * s
  k <- seq_len(K)
  lphi <- (nu / 2) * log(a * k) +
    log(besselK(a * k, nu = nu / 2, expon.scaled = TRUE)) - a * k -
    (nu / 2 - 1) * log(2) - lgamma(nu / 2)
  drop(1 + 2 * cos(outer(theta - mu, k)) %*% exp(lphi)) / (2 * pi)

}

# Its distribution function, from the same coefficients; the recursion is
# spelled out again so that dwt_cont() stays the timed reference
pwt_cont <- function(theta, mu = 0, s = 1, nu = 1, K = 400) {

  a <- sqrt(nu) * s
  k <- seq_len(K)
  lphi <- (nu / 2) * log(a * k) +
    log(besselK(a * k, nu = nu / 2, expon.scaled = TRUE)) - a * k -
    (nu / 2 - 1) * log(2) - lgamma(nu / 2)
  pcirc_fourier(theta = theta, mu = mu, coef = exp(lphi) / k)

}

}

## Timing
{

# Median of `reps` measurements, each of a block of `loops` calls sized so
# that the block runs at least `secs`: system.time() resolves a millisecond
tmed <- function(f, reps = 5, secs = 0.2) {

  loops <- 1
  repeat {

    el <- system.time(for (j in seq_len(loops)) f())["elapsed"]
    if (el >= secs) break
    loops <- loops * 4

  }
  unname(median(replicate(reps, system.time(for (j in seq_len(loops))
    f())["elapsed"]))) / loops

}

}

}

## Wrapped normal and von Mises
{

# Wrapped normal density: the wrapping sum for sigma < 1, where the Fourier
# series goes negative away from the mode, and the Fourier series otherwise
dwn <- function(theta, mu = 0, sigma = 1, K = max(20, ceiling(10 / sigma)),
                fourier = sigma >= 1) {

  if (fourier) {

    k <- seq_len(K)
    drop(1 + 2 * cos(outer(theta - mu, k)) %*%
           exp(-k^2 * sigma^2 / 2)) / (2 * pi)

  } else {

    twopik <- 2 * pi * (-5:5)  # dnorm(2 * pi * 5 / 1) is already ~ 1e-215
    rowSums(dnorm(outer(theta - mu, twopik, "+"), sd = sigma))

  }

}

# Anchored-at-0 cdf of a symmetric circular density from its cosine Fourier
# coefficients, coef = rho_k / k; pwn() and pvm() differ only in rho_k
pcirc_fourier <- function(theta, mu, coef) {

  k <- seq_along(coef)
  theta / (2 * pi) + (drop(sin(outer(theta - mu, k)) %*% coef) +
                        sum(sin(k * mu) * coef)) / pi

}

pwn <- function(theta, mu = 0, sigma = 1, K = max(20, ceiling(10 / sigma))) {

  k <- seq_len(K)
  pcirc_fourier(theta = theta, mu = mu, coef = exp(-k^2 * sigma^2 / 2) / k)

}

pvm <- function(theta, mu = 0, kappa,
                K = max(20, ceiling(kappa + 10 * sqrt(kappa) + 20))) {

  k <- seq_len(K)
  pcirc_fourier(theta = theta, mu = mu,
                coef = (besselI(kappa, nu = k, expon.scaled = TRUE) /
                          besselI(kappa, nu = 0, expon.scaled = TRUE)) / k)

}

}

## Likelihood inference
{

## Objectives and gradients
{

# Analytic scores of log dwt_odd in (mu, log s) (Proposition 4); returns a
# length(theta) x 2 matrix
score_wt_odd <- function(theta, mu = 0, s = 1, m = 0) {

  a <- sqrt(2 * m + 1) * s
  cj <- c_mj(a = a, m = m)
  u <- theta - mu
  P <- poisson_im(u, a = a, j_max = m + 1)
  A <- antider_im(u, a = a, j_max = m + 2)
  den <- drop(P[, 1:(m + 1), drop = FALSE] %*% cj)
  s_mu <- drop(A[, 3:(m + 3), drop = FALSE] %*% cj) / den
  s_ls <- drop(P[, 1:(m + 1), drop = FALSE] %*% (cj * (0:m)) -
                 a * (P[, 2:(m + 2), drop = FALSE] %*% cj)) / den
  cbind(mu = s_mu, logs = s_ls)

}

# Negative log-likelihood in par = (mu, log s) for fixed m, and its gradient
nll_wt_odd <- function(par, theta, m) {

  f <- dwt_odd(theta, mu = par[1], s = exp(par[2]), m = m)
  if (any(!is.finite(f)) || any(f <= 0)) return(1e10)
  -sum(log(f))

}

gr_wt_odd <- function(par, theta, m) {

  -colSums(score_wt_odd(theta, mu = par[1], s = exp(par[2]), m = m))

}

# Negative log-likelihood of the truncated wrapping approach, at fixed nu
# when m is given and with free nu through m = (exp(par[3]) - 1) / 2 if NULL
nll_wrap <- function(par, theta, m = NULL, K) {

  if (is.null(m)) m <- (exp(par[3]) - 1) / 2
  f <- dwt_wrap(theta, mu = par[1], s = exp(par[2]), m = m, K = K)
  if (any(!is.finite(f)) || any(f <= 0)) return(1e10)
  -sum(log(f))

}

# Central-difference gradient of an objective, the same derivative rule on
# every approach, so that a timing ratio prices densities and not gradients
gr_fd <- function(nll, h = 1e-5) {

  function(par, ...) {

    sapply(seq_along(par), function(i) {

      e <- replace(numeric(length(par)), i, h)
      (nll(par + e, ...) - nll(par - e, ...)) / (2 * h)

    })

  }

}

}

## Fitters
{

# Circular mean direction and mean resultant length, the moment starting
# values shared by the fitters; a list, so no names reach optim()'s par
circ_moments <- function(theta) {

  C <- mean(cos(theta))
  S <- mean(sin(theta))
  list(mu = atan2(S, C) %% (2 * pi), Rbar = sqrt(C^2 + S^2))

}

# ML fit at fixed m: moment starting values, BFGS on the analytic scores,
# and standard errors from the inverse empirical information
mle_wt_odd <- function(theta, m = 0) {

  m0 <- circ_moments(theta)
  start <- c(m0$mu, log(s_from_rho_odd(m0$Rbar, m = m)))
  o <- optim(start, nll_wt_odd, gr_wt_odd, theta = theta, m = m,
             method = "BFGS", control = list(maxit = 200, reltol = 1e-12))
  if (o$convergence != 0) {

    o <- optim(start, nll_wt_odd, theta = theta, m = m,
               method = "Nelder-Mead",
               control = list(maxit = 3e3, reltol = 1e-12))

  }
  s_hat <- exp(o$par[2])
  se <- tryCatch({

    S <- score_wt_odd(theta, mu = o$par[1], s = s_hat, m = m)
    sqrt(diag(solve(crossprod(S))))

  }, error = function(e) c(NA, NA))

  # The information is computed in log(s); se_s = s * se_ls is its
  # delta-method image on the s scale
  list(m = m, nu = 2 * m + 1, mu = o$par[1] %% (2 * pi), s = s_hat,
       rho = rho_wt_odd(s_hat, m), loglik = -o$value, se_mu = se[1],
       se_ls = se[2], se_s = se[2] * s_hat, aic = 2 * o$value + 2 * 3)

}

# Wrapped normal ML, log-likelihood recomputed with dwn() for comparability
mle_wn <- function(theta) {

  fit <- circular::mle.wrappednormal(circular::circular(theta))
  mu <- as.numeric(fit$mu) %% (2 * pi)
  sigma <- fit$sd
  list(mu = mu, sigma = sigma, rho = fit$rho,
       loglik = sum(log(dwn(theta, mu = mu, sigma = sigma))),
       aic = -2 * sum(log(dwn(theta, mu = mu, sigma = sigma))) + 2 * 2)

}

# von Mises ML via circular::mle.vonmises
mle_vm <- function(theta) {

  fit <- circular::mle.vonmises(circular::circular(theta), bias = FALSE)
  ll <- sum(log(circular::dvonmises(circular::circular(theta), mu = fit$mu,
                                    kappa = fit$kappa)))
  list(mu = as.numeric(fit$mu) %% (2 * pi), kappa = fit$kappa, loglik = ll,
       aic = -2 * ll + 2 * 2)

}

# Profile fit over the ladder m = 0, ..., m_max closed by the wrapped normal
# at its nu = Inf end, selected when it beats every rung
mle_wt_odd_profile <- function(theta, m_max = 15) {

  fits <- lapply(0:m_max, function(m) mle_wt_odd(theta, m = m))
  wn <- mle_wn(theta)
  ll <- sapply(fits, `[[`, "loglik")
  ll_all <- c(ll, wn$loglik)
  m_hat <- which.max(ll) - 1
  wn_end <- wn$loglik > max(ll)

  # The rungs within 2 log-likelihood units, as nu values; the upper end is
  # open when the wrapped normal or the last rung searched is inside
  keep <- c(2 * (0:m_max) + 1, Inf)[ll_all >= max(ll_all) - 2]
  list(fits = fits, loglik = ll, wn = wn, m_hat = m_hat,
       nu_hat = if (wn_end) Inf else 2 * m_hat + 1,
       best = if (wn_end) wn else fits[[m_hat + 1]],
       profile_set = keep,
       profile_nu = c(min(keep),
                      if (max(keep) >= 2 * m_max + 1) Inf else max(keep)))

}

# Density of the fit selected by mle_wt_odd_profile()
d_prof <- function(theta, prof) {

  b <- prof$best
  switch(is.finite(prof$nu_hat) + 1,
         dwn(theta, mu = b$mu, sigma = b$sigma),
         dwt_odd(theta, mu = b$mu, s = b$s, m = b$m))

}

}

}

## Goodness of fit
{

# Projected Anderson-Darling statistic for circular uniformity (via
# sphunif), on the PIT values mapped back to angles
pad_stat <- function(u) {

  as.numeric(sphunif::unif_stat(2 * pi * u, type = "PAD")$PAD)[1]

}

# Parametric-bootstrap p-value under the fitted rung, or under the wrapped
# normal end if m = Inf, refitting per sample; needs distinct angles, so
# grid data is dequantised (b13_theta)
gof_wt_odd <- function(theta, m, B = 999, seed = 20260805) {

  set.seed(seed)
  n <- length(theta)
  if (is.finite(m)) {

    fit <- function(th) mle_wt_odd(th, m = m)
    pit <- function(th, f) pwt_odd(th, mu = f$mu, s = f$s, m = m)
    rng <- function(f) rwt_odd(n, mu = f$mu, s = f$s, m = m)

  } else {

    fit <- mle_wn
    pit <- function(th, f) pwn(th, mu = f$mu, sigma = f$sigma)
    rng <- function(f) (f$mu + f$sigma * rnorm(n)) %% (2 * pi)

  }
  f0 <- fit(theta)
  T0 <- pad_stat(pit(theta, f0))
  Tb <- replicate(B, {

    thb <- rng(f0)
    pad_stat(pit(thb, fit(thb)))

  })
  list(stat = T0, p = (1 + sum(Tb >= T0)) / (B + 1), fit = f0)

}

# Dequantised fisherB13 angles: recorded to 1 degree, so each raw angle is
# perturbed by unif(-0.5, 0.5) degrees before doubling
b13_theta <- function(x, seed) {

  set.seed(seed)
  (2 * (x + runif(length(x), -0.5, 0.5)) * pi / 180) %% (2 * pi)

}

# Per-site seeds, so that the fits and the tests perturb identically
b13_seed <- function(nm) 20260815 + match(nm, paste0("set", 1:14))

}

## Plotting and LaTeX helpers
{

# Rainbow palette, darkened so that the yellow-green band stays legible
pal_wt <- function(k) rainbow(k, v = 0.85)

# Common axis font size: every panel is included at (its width) / 9.6 of the
# text width, so a common cex prints at a common size
cex_ax_wt <- 1.1

# Common legend font size, a touch below the axis one so that the legend does
# not compete with the labels
cex_leg_wt <- 0.95

# Decade labels 10^k: R's "1e-07" strings are as long as the gap between
# consecutive decades on these compressed ordinates, and run into each other
dec_lab <- function(k) parse(text = paste0("10^", k))

# Open a one-panel pdf with the common margins, axis offsets, and font
# sizes; the pointsize is set so that the axis text prints at about 6 pt
open_panel <- function(file, width = 3.2, height = 3.4,
                       mar = c(3.5, 4.1, 1.8, 0.5)) {

  pdf(file, width = width, height = height, pointsize = 12 * 0.85,
      useDingbats = FALSE)
  par(mar = mar, mgp = c(2.3, 0.7, 0),
      cex.axis = cex_ax_wt, cex.lab = cex_ax_wt)

}

fmt <- function(x, d = 2) formatC(x, format = "f", digits = d)

# As fmt(), but a negative number is wrapped in maths so that its sign is a
# minus and not the shorter hyphen of text mode
fmt_m <- function(x, d = 2) {

  s <- fmt(x, d)
  ifelse(x < 0, paste0("$", s, "$"), s)

}

# Scientific notation as LaTeX maths: sci(0.0042, 1) is "$4.2 \cdot 10^{-3}$"
sci <- function(x, d = 1) {

  s <- strsplit(formatC(x, format = "e", digits = d), "e")[[1]]
  sprintf("$%s \\cdot 10^{%d}$", s[1], as.integer(s[2]))

}

# LaTeX macro definition
mac <- function(name, x) cat(sprintf("\\newcommand{\\%s}{%s}\n", name, x))

}

}

# Both are gitignored, so they are absent in a fresh clone
dir.create("img", showWarnings = FALSE)
dir.create("tmp", showWarnings = FALSE)

## Simulations
{

# Cores for mclapply(); the datasets are generated serially, so the results
# do not depend on the count
cores <- max(1, parallel::detectCores() - 2, na.rm = TRUE)

## Estimation and model selection
{

# Parameters: odd nus or Inf, the wrapped normal end of the ladder
B <- 1000
ns <- c(50, 200, 500)
rhos <- c(0.5, 0.8)
nus <- c(1, 3, 5, 9, Inf)
m_max <- 10
mu <- pi
n_grid <- 5e3
grid_th <- seq(0, 2 * pi, length.out = n_grid + 1)[-(n_grid + 1)]
grid <- expand.grid(nu = nus, rho = rhos, n = ns)

# Loop over the cells
sm <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {

  nu <- grid$nu[i]
  rho <- grid$rho[i]
  n <- grid$n[i]
  odd <- is.finite(nu)
  set.seed(20260805 + i)
  if (odd) {

    s0 <- s_from_rho_odd(rho, m = (nu - 1) / 2)
    data <- replicate(B, rwt_odd(n, mu = mu, s = s0, m = (nu - 1) / 2),
                      simplify = FALSE)
    f_true <- dwt_odd(grid_th, mu = mu, s = s0, m = (nu - 1) / 2)

  } else {

    sigma0 <- sqrt(-2 * log(rho))
    data <- replicate(B, (mu + sigma0 * rnorm(n)) %% (2 * pi),
                      simplify = FALSE)
    f_true <- dwn(grid_th, mu = mu, sigma = sigma0)

  }
  reps <- parallel::mclapply(data, function(th) {

    prof <- mle_wt_odd_profile(th, m_max = m_max)

    # Nominal 95% Wald coverage at the DATA-GENERATING rung, the only rung
    # where both parameters are defined, and only for odd nu
    cover <- cover_s <- NA
    if (odd) {

      f0 <- prof$fits[[(nu - 1) / 2 + 1]]
      cover <- is.finite(f0$se_mu) &&
        abs(((f0$mu - mu + pi) %% (2 * pi)) - pi) <= qnorm(0.975) * f0$se_mu
      cover_s <- is.finite(f0$se_ls) &&
        abs(log(f0$s) - log(s0)) <= qnorm(0.975) * f0$se_ls

    }

    # Exact recovery and profile-set coverage, the WN end being nu = Inf
    c(d_mu = ((prof$best$mu - mu + pi) %% (2 * pi)) - pi,
      rho_hat = prof$best$rho, hit = prof$nu_hat == nu,
      hit_prof = nu %in% prof$profile_set, cover = cover, cover_s = cover_s,
      l1 = mean(abs(d_prof(grid_th, prof) - f_true)) * 2 * pi)

  }, mc.cores = cores)
  reps <- do.call(rbind, reps)
  data.frame(nu = nu, rho = rho, n = n,
             bias_mu = mean(reps[, "d_mu"]), sd_mu = sd(reps[, "d_mu"]),
             cover_mu = mean(reps[, "cover"]),
             bias_rho = mean(reps[, "rho_hat"]) - rho,
             sd_rho = sd(reps[, "rho_hat"]),
             cover_s = mean(reps[, "cover_s"]),
             p_hit = mean(reps[, "hit"]), p_prof = mean(reps[, "hit_prof"]),
             l1 = mean(reps[, "l1"]))

}))
save(sm, file = "tmp/wrapped_t_sim.RData")

}

## Accuracy and cost
{

# Parameters: the wrapping sum at two truncations against the closed form
# (Section 5.3); only the timings carry randomness
nus <- c(1, 3, 9, 21)
rhos <- c(0.1, 0.5, 0.9)
n_grid <- 5e3
Ks <- c(100, 1e3)
reps <- 5
th <- seq(0, 2 * pi, length.out = n_grid + 1)[-(n_grid + 1)]
grid <- expand.grid(nu = nus, rho = rhos)

# Maximum density error relative to the modal density (Remark 2)
err <- function(f, f_ref, f_mode) max(abs(f - f_ref)) / f_mode
acc <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {

  nu <- grid$nu[i]
  m <- (nu - 1) / 2
  s <- s_from_rho_odd(grid$rho[i], m = m)
  f_ref <- dwt_odd(th, mu = pi, s = s, m = m)
  f_mode <- dwt_odd(pi, mu = pi, s = s, m = m)
  err_wr <- sapply(Ks, function(K) {

    err(dwt_wrap(th, mu = pi, s = s, m = m, K = K), f_ref, f_mode)

  })
  t_wr <- sapply(Ks, function(K) {

    tmed(function() dwt_wrap(th, mu = pi, s = s, m = m, K = K), reps = reps)

  })

  # err(K) = c * K^-p on the two truncations; K_star is where it would
  # reach machine precision, and p ~ 0 that it already is at Ks[1]
  p <- log(err_wr[1] / err_wr[2]) / log(Ks[2] / Ks[1])
  eps <- .Machine$double.eps
  data.frame(nu = nu, rho = grid$rho[i], s = s,
             err_wr = err_wr[1], err_wrK = err_wr[2], p = p,
             K_star = if (p <= 0.1 || err_wr[1] <= eps) Ks[1]
                      else Ks[1] * (err_wr[1] / eps)^(1 / p),
             t_cl = tmed(function() dwt_odd(th, mu = pi, s = s, m = m),
                         reps = reps),
             t_wr = t_wr[1], t_wrK = t_wr[2])

}))
save(acc, file = "tmp/wrapped_t_accuracy.RData")

}


## MLE-level timing
{

# Parameters: the five fitters below on the same samples and starts
# (Section 5.3); the timings are a separate SERIAL pass
B <- 1000
ns <- c(50, 500)
rhos <- c(0.1, 0.5, 0.9)
nus <- c(1, 3, 9, 21)
K <- 100
m_max <- 15
ctrl <- list(maxit = 200, reltol = 1e-12)
fit_cl_fd <- function(th, st, m) {

  optim(st, nll_wt_odd, gr_fd(nll_wt_odd), theta = th, m = m,
        method = "BFGS", control = ctrl)

}
fit_wr_fd <- function(th, st, m) {

  optim(st, nll_wrap, gr_fd(nll_wrap), theta = th, m = m, K = K,
        method = "BFGS", control = ctrl)

}
fit_cl_an <- function(th, st, m) {

  optim(st, nll_wt_odd, gr_wt_odd, theta = th, m = m, method = "BFGS",
        control = ctrl)

}
fit_wr3 <- function(th, st, nu) {

  optim(c(st, log(nu)), nll_wrap, gr_fd(nll_wrap), theta = th, K = K,
        method = "BFGS", control = ctrl)

}
grid <- expand.grid(nu = nus, rho = rhos, n = ns)

# Loop over the cells
tm <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {

  nu <- grid$nu[i]
  n <- grid$n[i]
  m <- (nu - 1) / 2
  s0 <- s_from_rho_odd(grid$rho[i], m = m)
  set.seed(20260805 + 100 + i)
  data <- replicate(B, rwt_odd(n, mu = pi, s = s0, m = m), simplify = FALSE)
  start <- lapply(data, function(th) {

    m0 <- circ_moments(th)
    c(m0$mu, log(s_from_rho_odd(m0$Rbar, m = m)))

  })

  # Estimation quality, in parallel and untimed
  reps <- parallel::mclapply(seq_along(data), function(j) {

    th <- data[[j]]
    a <- fit_cl_fd(th, start[[j]], m)
    b <- fit_wr_fd(th, start[[j]], m)
    o3 <- fit_wr3(th, start[[j]], nu)
    c(d_mu_cl = ((a$par[1] - pi + pi) %% (2 * pi)) - pi,
      d_s_cl = exp(a$par[2]) - s0,
      d_mu_wr = ((b$par[1] - pi + pi) %% (2 * pi)) - pi,
      d_s_wr = exp(b$par[2]) - s0,
      dll_wr = nll_wt_odd(b$par, th, m) - nll_wt_odd(a$par, th, m),
      nu_wr3 = exp(o3$par[3]), fail_wr3 = o3$convergence != 0,
      fn_cl = unname(a$counts[1]), gr_cl = unname(a$counts[2]),
      fn_wr = unname(b$counts[1]), gr_wr = unname(b$counts[2]))

  }, mc.cores = cores)
  reps <- do.call(rbind, reps)

  # Every fit timed on its own, median over the B samples; Sys.time()
  # resolves a microsecond, three orders below the fastest fit
  one <- function(f, j) {

    t0 <- Sys.time()
    f(j)
    as.numeric(Sys.time() - t0, units = "secs")

  }
  per <- function(f) median(sapply(seq_len(B), function(j) one(f, j)))
  t_cl_fd <- per(function(j) fit_cl_fd(data[[j]], start[[j]], m))
  t_wr_fd <- per(function(j) fit_wr_fd(data[[j]], start[[j]], m))
  t_cl_an <- per(function(j) fit_cl_an(data[[j]], start[[j]], m))
  t_wr3 <- per(function(j) fit_wr3(data[[j]], start[[j]], nu))
  t_prof <- per(function(j) mle_wt_odd_profile(data[[j]], m_max = m_max))

  # A central-difference gradient costs 2 * npar densities
  ev <- function(fn, gr) median(reps[, fn] + 4 * reps[, gr])
  rmse <- function(d) sqrt(mean(d^2, na.rm = TRUE))
  data.frame(nu = nu, rho = grid$rho[i], n = n, s0 = s0,
             t_cl_fd = t_cl_fd, t_wr_fd = t_wr_fd, t_cl_an = t_cl_an,
             t_wr3 = t_wr3, t_prof = t_prof,
             ev_cl = ev("fn_cl", "gr_cl"), ev_wr = ev("fn_wr", "gr_wr"),
             fn_cl = median(reps[, "fn_cl"]), gr_cl = median(reps[, "gr_cl"]),
             fn_wr = median(reps[, "fn_wr"]), gr_wr = median(reps[, "gr_wr"]),
             dll_wr = median(reps[, "dll_wr"]),
             nu_wr3_iqr = IQR(reps[, "nu_wr3"]),
             fail_wr3 = mean(reps[, "fail_wr3"]),
             unscored = mean(!is.finite(reps[, "nu_wr3"]) |
                               reps[, "nu_wr3"] > 100),
             rmse_mu_cl = rmse(reps[, "d_mu_cl"]),
             rmse_mu_wr = rmse(reps[, "d_mu_wr"]),
             rmse_s_cl = rmse(reps[, "d_s_cl"]),
             rmse_s_wr = rmse(reps[, "d_s_wr"]),
             bias_s_cl = mean(reps[, "d_s_cl"]),
             bias_s_wr = mean(reps[, "d_s_wr"]))

}))
save(tm, file = "tmp/wrapped_t_mle.RData")

}

## Closed-form convergence
{

# Backs the Section 5.3 claim that the closed-form fit converged in every
# replicate of the MLE-level timing grid; same samples and starts
B <- 1000
grid <- expand.grid(nu = c(1, 3, 9, 21), rho = c(0.1, 0.5, 0.9),
                    n = c(50, 500))
ctrl <- list(maxit = 200, reltol = 1e-12)
fail_cl <- sapply(seq_len(nrow(grid)), function(i) {

  m <- (grid$nu[i] - 1) / 2
  s0 <- s_from_rho_odd(grid$rho[i], m = m)
  set.seed(20260805 + 100 + i)
  data <- replicate(B, rwt_odd(grid$n[i], mu = pi, s = s0, m = m),
                    simplify = FALSE)
  mean(unlist(parallel::mclapply(data, function(th) {

    m0 <- circ_moments(th)
    st <- c(m0$mu, log(s_from_rho_odd(m0$Rbar, m = m)))
    optim(st, nll_wt_odd, gr_wt_odd, theta = th, m = m, method = "BFGS",
          control = ctrl)$convergence != 0

  }, mc.cores = cores)))

})
stopifnot(max(fail_cl) == 0)

}

}

## Approximations
{

## von Mises
{

# Parameters (Section 6): the moment-matched rung, the L1-optimal rung, the
# continuous-nu, wrapped normal, and wrapped Cauchy fits
rhos <- seq(0.01, 0.99, by = 0.01)
m_max <- 60
n_grid <- 5e3
th <- seq(0, 2 * pi, length.out = n_grid + 1)[-(n_grid + 1)]
h <- 2 * pi / n_grid
l1 <- function(f, g) sum(abs(f - g)) * h
vm <- do.call(rbind, lapply(rhos, function(rho) {

  kappa <- as.numeric(circular::A1inv(rho))
  f_vm <- as.numeric(circular::dvonmises(circular::circular(th),
                                         mu = circular::circular(0),
                                         kappa = kappa))
  F_vm <- pvm(th, mu = 0, kappa = kappa)  # exact series, anchored at 0

  # Moment matching: the scale of each rung solves e^{-a} P_m(a) = rho,
  # and the L1 distance is U-shaped in nu, so the best rung exists
  s_mom <- sapply(0:m_max, function(m) s_from_rho_odd(rho, m = m))
  l1_mom <- sapply(0:m_max, function(m)
    l1(dwt_odd(th, s = s_mom[m + 1], m = m), f_vm))
  j <- which.min(l1_mom)
  supF_mom <- max(abs(pwt_odd(th, mu = 0, s = s_mom[j], m = j - 1) - F_vm))

  # Odd grid: L1-optimal scale per rung, kept as the benchmark that
  # moment matching is measured against
  per_m <- lapply(0:m_max, function(m) {

    o <- optimize(function(ls) l1(dwt_odd(th, s = exp(ls), m = m), f_vm),
                  interval = log(s_from_rho_odd(rho, m = m)) + c(-1, 1))
    list(m = m, s = exp(o$minimum), l1 = o$objective)

  })
  l1s <- sapply(per_m, `[[`, "l1")
  i <- which.min(l1s)
  s_star <- per_m[[i]]$s
  m_star <- per_m[[i]]$m
  supF <- max(abs(pwt_odd(th, mu = 0, s = s_star, m = m_star) - F_vm))

  # Continuous nu, started at the odd optimum
  oc <- optim(c(log(2 * m_star + 1), log(s_star)), function(par) {

    l1(dwt_cont(th, s = exp(par[2]), nu = exp(par[1])), f_vm)

  }, method = "Nelder-Mead", control = list(reltol = 1e-10))
  supF_cont <- max(abs(pwt_cont(th, s = exp(oc$par[2]),
                                nu = exp(oc$par[1])) - F_vm))

  # Wrapped normal and wrapped Cauchy L1-optimal fits
  own <- optimize(function(lsig) l1(dwn(th, sigma = exp(lsig)), f_vm),
                  interval = log(sqrt(-2 * log(rho))) + c(-1, 1))
  supF_wn <- max(abs(pwn(th, sigma = exp(own$minimum)) - F_vm))
  supF_wc <- max(abs(pwt_odd(th, s = per_m[[1]]$s, m = 0) - F_vm))
  data.frame(rho = rho, kappa = kappa, nu_mom = 2 * (j - 1) + 1,
             s_mom = s_mom[j], l1_mom = l1_mom[j], supF_mom = supF_mom,
             nu_star = 2 * m_star + 1, s_star = s_star, l1_odd = l1s[i],
             supF_odd = supF, nu_cont = exp(oc$par[1]), l1_cont = oc$value,
             supF_cont = supF_cont, l1_wn = own$objective,
             supF_wn = supF_wn, l1_wc = l1s[1], supF_wc = supF_wc)

}))
save(vm, file = "tmp/wrapped_t_vm.RData")

}

## Wrapped normal
{

# Parameters: Kolmogorov and total-variation distances of the rho-matched
# wrapped t to the wrapped normal, across (sigma, nu)
sigmas <- c(0.3, 0.5, 1, 2)
nus <- c(1, 3, 5, 11, 21, 51, 101)
n_grid <- 5e3
th <- seq(0, 2 * pi, length.out = n_grid + 1)[-(n_grid + 1)]
h <- 2 * pi / n_grid
grid <- expand.grid(sigma = sigmas, nu = nus)
wn <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {

  sigma <- grid$sigma[i]
  m <- (grid$nu[i] - 1) / 2
  s <- s_from_rho_odd(exp(-sigma^2 / 2), m = m)
  f_wt <- dwt_odd(th, s = s, m = m)
  f_wn <- dwn(th, sigma = sigma)
  data.frame(sigma = sigma, nu = grid$nu[i], s = s,
             kolm = max(abs(pwt_odd(th, s = s, m = m) -
                              pwn(th, sigma = sigma))),
             tv = 0.5 * sum(abs(f_wt - f_wn)) * h)

}))
save(wn, file = "tmp/wrapped_t_wn.RData")

}

}

## Figures
{

## Figure 1
{

# Densities at fixed rho, log-scale tails, and circular kurtosis
th <- seq(-pi, pi, length.out = 401)
ms <- c(0, 1, 2, 4, 10)
cols <- pal_wt(5)

# The WN reference is a sixth column in (a) and (b), grey dashed as in
# (c); the single legend of the figure sits in (a)
ltys <- c(rep(1, 5), 2)
cols_wn <- c(cols, "grey50")

# (a) densities at rho = 0.6
open_panel("img/fig1a.pdf")
dens <- sapply(ms, function(m) dwt_odd(th %% (2 * pi), mu = 0,
                                       s = s_from_rho_odd(0.6, m), m = m))
dens <- cbind(dens, dwn(th %% (2 * pi), mu = 0, sigma = sqrt(-2 * log(0.6))))
matplot(th, dens, type = "l", lty = ltys, col = cols_wn, lwd = 1.3,
        xlab = expression(theta), ylab = "Density", axes = FALSE,
        ylim = c(0, max(dens) * 1.4))
axis(1, at = c(-pi, -pi / 2, 0, pi / 2, pi),
     labels = expression(-pi, -pi / 2, 0, pi / 2, pi))
axis(2)
box()
legend("top", bty = "n", lty = ltys, col = cols_wn, lwd = 1.3,
       cex = cex_leg_wt, ncol = 2, seg.len = 2.5,
       legend = c(expression(nu == 1), expression(nu == 3),
                  expression(nu == 5), expression(nu == 9),
                  expression(nu == 21), "WN"))
mtext("(a)", side = 3, line = 0.4, adj = 0, cex = cex_ax_wt)
dev.off()

# (b) log-densities at rho = 0.9
open_panel("img/fig1b.pdf")
dens <- sapply(ms, function(m) dwt_odd(th %% (2 * pi), mu = 0,
                                       s = s_from_rho_odd(0.9, m), m = m))
dens <- cbind(dens, dwn(th %% (2 * pi), mu = 0, sigma = sqrt(-2 * log(0.9))))
matplot(th, log(dens), type = "l", lty = ltys, col = cols_wn, lwd = 1.3,
        xlab = expression(theta), ylab = "Log-density", axes = FALSE)
axis(1, at = c(-pi, -pi / 2, 0, pi / 2, pi),
     labels = expression(-pi, -pi / 2, 0, pi / 2, pi))
axis(2)
box()
mtext("(b)", side = 3, line = 0.4, adj = 0, cex = cex_ax_wt)
dev.off()

# (c) circular kurtosis against rho, on a log1p ordinate so that the
# nu = 1 explosion near rho = 1 does not flatten the higher rungs
open_panel("img/fig1c.pdf")
rhos <- seq(0.05, 0.95, by = 0.01)
kurt <- sapply(ms, function(m) {

  sapply(rhos, function(rho) kurt_wt_odd(s_from_rho_odd(rho, m), m = m))

})
ticks <- c(0, 1, 3, 10, 30)
matplot(rhos, log1p(kurt), type = "l", lty = 1, col = cols, lwd = 1.3,
        xlab = expression(rho), ylab = "Circular kurtosis",
        axes = FALSE, ylim = c(0, max(log1p(kurt))))
axis(1)
axis(2, at = log1p(ticks), labels = ticks)
box()
abline(h = 0, lty = 2, col = "grey50", lwd = 1.2)
mtext("(c)", side = 3, line = 0.4, adj = 0, cex = cex_ax_wt)
dev.off()

}

## Figure 2
{

# von Mises approximation: L1 distances of the approximating families,
# sup-error of the matched cdf, and the U-shape in nu
load("tmp/wrapped_t_vm.RData")
cols <- pal_wt(4)

# (a) L1 to the vM: the moment-matched rung against the L1-optimal one,
# dashed in the same colour as they nearly coincide, and the competitors
open_panel("img/fig2a.pdf")
y <- cbind(vm$l1_mom, vm$l1_odd, vm$l1_cont, vm$l1_wn, vm$l1_wc)
matplot(vm$rho, y, type = "l", lty = c(1, 2, 1, 1, 1),
        col = cols[c(1, 1, 2, 3, 4)], log = "y",
        lwd = 1.3, xlab = expression(rho),
        ylab = expression(paste("||", f[vM] - f^symbol("\052"), "||"[1])),
        axes = FALSE, ylim = c(min(y), max(y) * 60))
axis(1)
axis(2, at = 10^seq(-8, 0, by = 2), labels = dec_lab(seq(-8, 0, by = 2)),
     gap.axis = -1)
box()

# Per-column text widths, so that the box hugs the labels and the legend is
# centred on its ink and not on a box padded by the narrow second column
legend("top", bty = "n", lty = c(1, 2, 1, 1, 1),
       col = cols[c(1, 1, 2, 3, 4)], lwd = 1.3, cex = cex_leg_wt, ncol = 2,
       x.intersp = 0.6, seg.len = 2.5,
       text.width = strwidth(c("Matched WT", "WN"), cex = cex_leg_wt),
       legend = c("Matched WT", "Optimal WT", "WT", "WN", "WC"))
mtext("(a)", side = 3, line = 0.4, adj = 0, cex = cex_ax_wt)
dev.off()

# (b) sup-error of the cdfs of the same five fits of (a), whose legend is
# shared; the ordinate is cropped at 10^-7, which only the continuous-nu
# fit reaches, at two concentrations
open_panel("img/fig2b.pdf")
y <- cbind(vm$supF_mom, vm$supF_odd, vm$supF_cont, vm$supF_wn, vm$supF_wc)
matplot(vm$rho, y, type = "l", lty = c(1, 2, 1, 1, 1),
        col = cols[c(1, 1, 2, 3, 4)], log = "y", lwd = 1.3,
        xlab = expression(rho), axes = FALSE,
        ylab = expression(paste("||", F[vM] -
                                F^symbol("\052"), "||"[infinity])),
        ylim = c(1e-7, max(y)))
axis(1)
axis(2, at = 10^(-7:-1), labels = dec_lab(-7:-1), gap.axis = -1)
box()
mtext("(b)", side = 3, line = 0.4, adj = 0, cex = cex_ax_wt)
dev.off()

# (c) L1 against nu at four concentrations, with the wrapped normal floor
# grey dashed; recomputed here rather than widening the vm data frame
open_panel("img/fig2c.pdf")
rhos_u <- c(0.1, 0.5, 0.9)
cols_u <- pal_wt(3)
m_max <- 60
n_grid <- 5e3
th <- seq(0, 2 * pi, length.out = n_grid + 1)[-(n_grid + 1)]
h <- 2 * pi / n_grid
l1 <- function(f, g) sum(abs(f - g)) * h
nus <- 2 * (0:m_max) + 1
fl <- numeric(length(rhos_u))
u <- sapply(seq_along(rhos_u), function(i) {

  rho <- rhos_u[i]
  kappa <- as.numeric(circular::A1inv(rho))
  f_vm <- as.numeric(circular::dvonmises(circular::circular(th),
                                         mu = circular::circular(0),
                                         kappa = kappa))
  fl[i] <<- l1(dwn(th, sigma = sqrt(-2 * log(rho))), f_vm)
  sapply(0:m_max, function(m)
    l1(dwt_odd(th, s = s_from_rho_odd(rho, m = m), m = m), f_vm))

})
matplot(nus, u, type = "l", lty = 1, col = cols_u, lwd = 1.3, log = "xy",
        xlab = expression(nu), axes = FALSE,
        ylab = expression(paste("||", f[vM] - f[WT]^symbol("\052"),
                                "||"[1])),
        ylim = c(1e-4, 2))
axis(1, at = c(1, 2, 5, 10, 20, 50, 100), gap.axis = -1)
axis(2, at = 10^(-4:0), labels = dec_lab(-4:0), gap.axis = -1)
box()

# Each floor in the colour of its rho, the legend key staying generic
abline(h = fl, lty = 2, col = cols_u, lwd = 1)

# The U-shapes leave the foot of the ordinate free, so the legend sits there
legend("bottom", bty = "n", lty = c(rep(1, 3), 2), col = c(cols_u, "grey50"),
       lwd = 1.3, cex = cex_leg_wt, ncol = 2, x.intersp = 0.6,
       seg.len = 2.5,
       legend = c(parse(text = paste0("rho == ", rhos_u)), "WN floor"))
mtext("(c)", side = 3, line = 0.4, adj = 0, cex = cex_ax_wt)
dev.off()

}

## Figure 3
{

# Wrapped normal surrogate: L1 and cdf sup distances against nu, and the
# contrast with the truncated Fourier series at sigma = 0.3
load("tmp/wrapped_t_wn.RData")
cols <- pal_wt(4)
sig <- sort(unique(wn$sigma))
nus <- sort(unique(wn$nu))

# (a) L1 distance, twice the total variation distance
open_panel("img/fig3a.pdf")
kol <- sapply(sig, function(s) 2 * wn$tv[wn$sigma == s])
matplot(nus, kol, type = "b", pch = 16, lty = 1, col = cols,
        log = "xy", lwd = 1.2, cex = 0.6, xlab = expression(nu),
        ylab = expression(paste("||", f[WN] - f[WT]^symbol("\052"),
                                "||"[1])),
        axes = FALSE, xlim = c(1, max(nus)),
        ylim = c(min(kol), max(kol) * 25))
axis(1, at = c(1, 2, 5, 10, 20, 50, 100), gap.axis = -1)
axis(2, at = 10^(-4:1), labels = dec_lab(-4:1), gap.axis = -1)
box()

# 1 / nu reference slope
lines(nus, 1 / nus, lty = 2, col = "grey50", lwd = 1.2)
legend("top", bty = "n", lty = c(rep(1, 4), 2), pch = c(rep(16, 4), NA),
       col = c(cols, "grey50"), lwd = 1.2, cex = cex_leg_wt, pt.cex = 0.6,
       ncol = 2, x.intersp = 0.5, seg.len = 2.5,
       legend = c(parse(text = paste0("sigma == ", sig)),
                  expression("Slope" ~ -1)))
mtext("(a)", side = 3, line = 0.4, adj = 0, cex = cex_ax_wt)
dev.off()

# (b) sup-error of the matched cdf, on the same scales as (a)
open_panel("img/fig3b.pdf")
kolm <- sapply(sig, function(s) wn$kolm[wn$sigma == s])
matplot(nus, kolm, type = "b", pch = 16, lty = 1, col = cols,
        log = "xy", lwd = 1.2, cex = 0.6, xlab = expression(nu),
        ylab = expression(paste("||", F[WN] - F[WT]^symbol("\052"),
                                "||"[infinity])),
        axes = FALSE, xlim = c(1, max(nus)), ylim = c(1e-6, 1))
axis(1, at = c(1, 2, 5, 10, 20, 50, 100), gap.axis = -1)

# gap.axis = -1 keeps every decade labelled on the crowded ordinate
axis(2, at = 10^(-6:0), labels = dec_lab(-6:0), gap.axis = -1)
box()

# The curves leave the foot of the fixed ordinate free, so the legend sits
# there rather than at the top, where they reach the frame
legend("bottom", bty = "n", lty = 1, pch = 16, col = cols, lwd = 1.2,
       cex = cex_leg_wt, pt.cex = 0.6, ncol = 2, x.intersp = 0.5,
       legend = parse(text = paste0("sigma == ", sig)))
mtext("(b)", side = 3, line = 0.4, adj = 0, cex = cex_ax_wt)
dev.off()

# (c) densities at sigma = 0.3 on an asinh ordinate, magnifying the zero
# region where the truncated series dips negative
open_panel("img/fig3c.pdf")
th <- seq(-pi, pi, length.out = 501)
sigma <- 0.3
m21 <- 10
s21 <- s_from_rho_odd(exp(-sigma^2 / 2), m = m21)
f <- cbind(dwn(th %% (2 * pi), sigma = sigma),
           dwt_odd(th %% (2 * pi), s = s21, m = m21),
           dwn(th %% (2 * pi), sigma = sigma, K = 3, fourier = TRUE),
           dwn(th %% (2 * pi), sigma = sigma, K = 8, fourier = TRUE))
tr <- function(y) asinh(y / 0.05)
ticks <- c(-0.1, 0, 0.1, 0.4, 1.3)

# The ordinate is stretched above the modes to clear the legend
matplot(th, tr(f), type = "l", lty = 1, col = cols, lwd = 1.2,
        xlab = expression(theta), ylab = "Density", axes = FALSE,
        ylim = c(min(tr(f)), tr(16)))
axis(1, at = c(-pi, -pi / 2, 0, pi / 2, pi),
     labels = expression(-pi, -pi / 2, 0, pi / 2, pi))

# gap.axis = -1 keeps every label on the crowded stretched ordinate
axis(2, at = tr(ticks), labels = ticks, gap.axis = -1)
box()
abline(h = 0, lty = 2, col = "grey50")
legend("top", bty = "n", lty = 1, col = cols, lwd = 1.2, cex = cex_leg_wt,
       ncol = 1, x.intersp = 0.6,
       legend = c("WN", expression("WT," ~ nu == 21),
                  "WN Fourier, K = 3", "WN Fourier, K = 8"))
mtext("(c)", side = 3, line = 0.4, adj = 0, cex = cex_ax_wt)
dev.off()

}

}

## Application
{

## Termite fits
{

# Parameters: the ladder m = 0, ..., m_max closed by the wrapped normal, and
# B bootstrap replicates of the PAD test at the selected rung
m_max <- 30
B <- 999
data("fisherB13", package = "circular")

# Fit all the sites on the dequantised doubled angles (the data are axes).
# SERIAL: sphunif's compiled statistic aborts a worker forked after mclapply
fits <- list()
app <- NULL
for (nm in names(fisherB13)) {

  th <- b13_theta(as.numeric(fisherB13[[nm]]), seed = b13_seed(nm))
  prof <- mle_wt_odd_profile(th, m_max = m_max)
  fit_vm <- mle_vm(th)
  fits[[nm]] <- list(th = th, prof = prof, vm = fit_vm)

  # AIC with three parameters for the selected WT, also at the WN end, and
  # two for the competing WC, WN, and vM
  ll_wt <- prof$best$loglik
  aics <- c(WT = -2 * ll_wt + 6, WC = -2 * prof$loglik[1] + 4,
            WN = -2 * prof$wn$loglik + 4, vM = -2 * fit_vm$loglik + 4)
  g <- gof_wt_odd(th, m = (prof$nu_hat - 1) / 2, B = B)
  app <- rbind(app, data.frame(site = nm, n = length(th),
                               Rbar = circ_moments(th)$Rbar,
                               nu_hat = prof$nu_hat,
                               prof_lo = prof$profile_nu[1],
                               prof_hi = prof$profile_nu[2], ll_wt = ll_wt,
                               dll_wc = ll_wt - prof$loglik[1],
                               dll_wn = ll_wt - prof$wn$loglik,
                               dll_vm = ll_wt - fit_vm$loglik,
                               winner = names(which.min(aics)), gof_p = g$p))

}
save(app, fits, file = "tmp/wrapped_t_termites.RData")

}

## Figure 4
{

# Three termite sites (doubled angles on (-pi, pi]) with fitted WT, WC, WN,
# and vM densities and a rug, plus the PIT PP-plot for set13
load("tmp/wrapped_t_termites.RData")
cols <- pal_wt(4)
panels <- c("set13", "set12", "set6")
labs <- c("(a)", "(b)", "(c)")
grid <- seq(-pi, pi, length.out = 401)
for (i in seq_along(panels)) {

  nm <- panels[i]
  th <- fits[[nm]]$th
  prof <- fits[[nm]]$prof
  fit_vm <- fits[[nm]]$vm
  th_c <- ((th + pi) %% (2 * pi)) - pi
  f_wt <- d_prof(grid, prof)
  f_wc <- dwt_odd(grid, mu = prof$fits[[1]]$mu, s = prof$fits[[1]]$s, m = 0)
  f_wn <- dwn(grid, mu = prof$wn$mu, sigma = prof$wn$sigma)
  f_vm <- as.numeric(circular::dvonmises(circular::circular(grid),
                                         mu = circular::circular(fit_vm$mu),
                                         kappa = fit_vm$kappa))

  # Breaks offset by half a bin past +/-pi, so a bin is centred at 0
  open_panel(paste0("img/fig4", letters[i], ".pdf"), width = 2.4,
             height = 2.55, mar = c(3.5, 3.5, 1.8, 0.4))
  hist(th_c, breaks = seq(-pi - pi / 20, pi + pi / 20, by = pi / 10),
       freq = FALSE, col = "grey90", border = "grey60", main = "",
       xlab = expression(theta), ylab = "Density", axes = FALSE,
       xlim = c(-pi, pi), ylim = c(0, 1.75))
  axis(1, at = c(-pi, -pi / 2, 0, pi / 2, pi),
       labels = expression(-pi, -pi / 2, 0, pi / 2, pi))
  axis(2)
  box()
  rug(th_c, ticksize = 0.03, col = "grey40")

  # Worst to best fit, so that WT sits on top
  lines(grid, f_vm, lty = 1, col = cols[4], lwd = 1.2)
  lines(grid, f_wn, lty = 1, col = cols[3], lwd = 1.2)
  lines(grid, f_wc, lty = 1, col = cols[2], lwd = 1.2)
  lines(grid, f_wt, lty = 1, col = cols[1], lwd = 1.4)
  if (i == 1) {

    # The mass sits at the centre of (-pi, pi], so the corner is free and
    # the curves keep the whole height of the panel
    legend("topright", bty = "n", lty = 1, col = cols,
           lwd = c(1.4, 1.2, 1.2, 1.2), cex = cex_leg_wt,
           legend = c("WT", "WC", "WN", "vM"))

  }
  nu_lab <- if (is.finite(prof$nu_hat)) prof$nu_hat else quote(infinity)
  mtext(bquote(.(labs[i]) ~ "Site" ~ .(sub("set", "", nm)) * "," ~
                 hat(nu) == .(nu_lab)),
        side = 3, line = 0.4, adj = 0, cex = cex_ax_wt)
  dev.off()

}

# (d) PIT PP-plot for set13
open_panel("img/fig4d.pdf", width = 2.4, height = 2.55,
           mar = c(3.5, 3.5, 1.8, 0.4))
th <- fits[["set13"]]$th
best <- fits[["set13"]]$prof$best
u <- sort(pwt_odd(th, mu = best$mu, s = best$s, m = best$m))
n <- length(u)
plot((seq_len(n) - 0.5) / n, u, pch = 16, cex = 0.5, col = pal_wt(3)[1],
     xlab = "Uniform quantiles", ylab = "PIT values", axes = FALSE)
qs <- c(0, 0.25, 0.5, 0.75, 1)
axis(1, at = qs, labels = c("0", "0.25", "0.5", "0.75", "1"))
axis(2, at = qs, labels = c("0", "0.25", "0.5", "0.75", "1"))
box()
abline(0, 1, lty = 2, col = "grey50")
mtext("(d) Site 13, PIT", side = 3, line = 0.4, adj = 0, cex = cex_ax_wt)
dev.off()

}

}

## LaTeX
{

load("tmp/wrapped_t_sim.RData")
load("tmp/wrapped_t_accuracy.RData")
load("tmp/wrapped_t_mle.RData")
load("tmp/wrapped_t_vm.RData")
load("tmp/wrapped_t_wn.RData")
load("tmp/wrapped_t_termites.RData")

## Tables
{

# Table 1 body: weights for the first rungs at two concentrations, the
# repeated rho label blanked and the unused cells dashed
cat("== Table 1 body (Poisson-kernel-power weights) ==\n")
for (rho in c(0.5, 0.8)) {

  for (nu in c(3, 5, 7, 9)) {

    m <- (nu - 1) / 2
    w <- weights_wt_odd(m = m, s = s_from_rho_odd(rho, m = m))
    cells <- c(paste0("$", fmt(w, 4), "$"), rep("---", 5 - length(w)))
    cat(sprintf("%s & %d & %s & $%s$ \\\\\n",
                if (nu == 3) fmt(rho, 1) else "   ", nu,
                paste(cells, collapse = " & "), fmt(sum(w), 4)))

  }

}

# Table 2 body: simulation study, the n = 50 and n = 500 slices (n = 200 is
# computed but not reported), with the repeated n and rho labels blanked;
# both coverages are undefined at the wrapped normal end
cat("== Table 2 body (simulation study, n in {50, 500}) ==\n")
s <- sm[sm$n %in% c(50, 500), ]
s <- s[order(s$n, s$rho, s$nu), ]
na_dash <- function(x) if (is.na(x)) "---" else fmt(x)
for (i in seq_len(nrow(s))) {

  new_n <- i == 1 || s$n[i] != s$n[i - 1]
  new_rho <- new_n || s$rho[i] != s$rho[i - 1]
  cat(sprintf(
    "%s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\\n",
    if (new_n) sprintf("%d", s$n[i]) else "",
    if (new_rho) fmt(s$rho[i], 1) else "",
    ifelse(is.finite(s$nu[i]), s$nu[i], "$\\infty$"),
    fmt_m(100 * s$bias_mu[i]), fmt(100 * s$sd_mu[i]),
    na_dash(s$cover_mu[i]), fmt_m(100 * s$bias_rho[i]),
    fmt(100 * s$sd_rho[i]), na_dash(s$cover_s[i]),
    fmt(s$p_hit[i]), fmt(s$p_prof[i]), fmt(s$l1[i], 3)))

}

# Table 3 body: accuracy and cost of the closed form against the wrapping
# sum (Section 5.3), at the evaluation and at the fitting level
cat("== Table 3 body (accuracy and cost of the two approaches) ==\n")
acc <- acc[order(acc$nu, acc$rho), ]
for (i in seq_len(nrow(acc))) {

  nu_txt <- if (i > 1 && acc$nu[i] == acc$nu[i - 1]) "" else
    sprintf("%d", acc$nu[i])

  # Row of the timing grid holding this (nu, rho) cell at sample size n
  cell <- function(n) tm$nu == acc$nu[i] & tm$rho == acc$rho[i] & tm$n == n
  ms <- function(n, col, d) fmt(1e3 * tm[[col]][cell(n)], d)
  fac <- function(n, num, den) {

    j <- cell(n)
    fmt(tm[[num]][j] / tm[[den]][j], 1)

  }
  cat(sprintf(
    "%s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\\n",
    nu_txt, fmt(acc$rho[i], 1), sci(acc$err_wr[i], 1),
    sci(acc$err_wrK[i], 1),
    ms(50, "t_cl_an", 2), ms(500, "t_cl_an", 2),
    ms(50, "t_prof", 1), ms(500, "t_prof", 1),
    fac(50, "t_wr_fd", "t_cl_an"), fac(500, "t_wr_fd", "t_cl_an"),
    fac(50, "t_wr3", "t_prof"), fac(500, "t_wr3", "t_prof")))

}

# Table 4 body: recommended moment-matched von Mises approximation
cat("== Table 4 body (von Mises approximation lookup) ==\n")
v <- vm[round(vm$rho, 2) %in% round(seq(0.1, 0.9, by = 0.1), 2), ]
for (i in seq_len(nrow(v))) {

  cat(sprintf("%s & %s & %d & %s & %s & %s \\\\\n",
              fmt(v$rho[i], 1), fmt(v$kappa[i], 3), v$nu_mom[i],
              fmt(v$s_mom[i], 4), sci(v$l1_mom[i], 1),
              sci(v$supF_mom[i], 1)))

}

# Table 5 body: cheapest rung approximating the wrapped normal within tol
# in L1, with the scale matched through rho as in the wn block
cat("== Table 5 body (wrapped normal approximation lookup) ==\n")
tol <- 0.1
n_grid <- 5e3
th <- seq(0, 2 * pi, length.out = n_grid + 1)[-(n_grid + 1)]
h <- 2 * pi / n_grid
for (rho in seq(0.1, 0.9, by = 0.1)) {

  sigma <- sqrt(-2 * log(rho))
  f_wn <- dwn(th, mu = 0, sigma = sigma)
  F_wn <- pwn(th, mu = 0, sigma = sigma)
  for (m in 0:60) {

    s <- s_from_rho_odd(rho, m = m)
    l1 <- sum(abs(f_wn - dwt_odd(th, mu = 0, s = s, m = m))) * h
    if (l1 <= tol) {

      supF <- max(abs(F_wn - pwt_odd(th, mu = 0, s = s, m = m)))
      cat(sprintf("%s & %s & %d & %s & %s & %s \\\\\n",
                  fmt(rho, 1), fmt(sigma, 3), 2 * m + 1, fmt(s, 4),
                  sci(l1, 1), sci(supF, 1)))
      break

    }

  }

}

# Table 6 body: termite mounds, 14 sites, the wrapped normal end as infinity
cat("== Table 6 body (termite mounds, doubled angles) ==\n")
inf_txt <- function(x) ifelse(is.finite(x), x, "\\infty")
for (i in seq_len(nrow(app))) {

  cat(sprintf(
    "%s & %d & %s & $%s$ & $[%s, %s]$ & %s & %s & %s & %s & %s & %s \\\\\n",
    sub("set", "", app$site[i]), app$n[i], fmt(app$Rbar[i], 3),
    inf_txt(app$nu_hat[i]), inf_txt(app$prof_lo[i]), inf_txt(app$prof_hi[i]),
    fmt_m(app$ll_wt[i]), fmt_m(app$dll_wc[i]), fmt_m(app$dll_wn[i]),
    fmt_m(app$dll_vm[i]), app$winner[i], fmt(app$gof_p[i], 3)))

}

}

## Macros
{

# Inline-number macros for Sections 5-7
cat("== Macros (generated by R/odd_wrapped_t.R) ==\n")

# Correct digits left by the naive D(u) form (Remark 1), worst case

# Accuracy study (Section 5.3): errors relative to the modal density
mac("WTerrwr", sci(max(acc$err_wr), 1))
mac("WTerrwrK", sci(max(acc$err_wrK), 1))
mac("WTerrwrthree", sci(max(acc$err_wr[acc$nu == 3]), 1))
mac("WTevalwr", fmt(median(acc$t_wr / acc$t_cl), 0))
mac("WTevalwrK", fmt(median(acc$t_wrK / acc$t_cl), 0))

# Truncation reaching machine precision, extrapolated from the O(K^-nu)
# decay; from nu = 9 the wrapping sum is already there
mac("WTKstarone", sci(max(acc$K_star[acc$nu == 1]), 0))
mac("WTKstarthree", sci(max(acc$K_star[acc$nu == 3]), 0))

# MLE-level comparison (Section 5.3): the free-nu wrapping fit against the
# fixed-rung closed form and against the whole odd-grid profile
mac("WTmlewr", fmt(median(tm$t_wr3 / tm$t_cl_an), 0))
mac("WTmleprofwr", fmt(median(tm$t_wr3 / tm$t_prof), 1))
mac("WTfailwr", fmt(100 * max(tm$fail_wr3), 0))
mac("WTunscoredwr", fmt(100 * max(tm$unscored), 0))

# Fixed-nu (mu, s) exercise: the Table 3 ratio, which varies with nu and
# n, so it is bracketed by its two extreme cells rather than averaged
r_fix <- tm$t_wr_fd / tm$t_cl_an
mac("WTmlefixlo",
    fmt(median(r_fix[tm$nu == max(tm$nu) & tm$n == min(tm$n)]), 0))
mac("WTmlefixhi",
    fmt(median(r_fix[tm$nu == min(tm$nu) & tm$n == max(tm$n)]), 0))
int <- tm$rho >= 0.5
mac("WTmleagree",
    paste0(fmt(100 * max(abs(c(tm$rmse_mu_wr / tm$rmse_mu_cl,
                               tm$rmse_s_wr / tm$rmse_s_cl)[c(int, int)] -
                             1)), 1), "\\pct{}"))
lo <- tm$nu == 1 & tm$rho == 0.1 & tm$n == max(tm$n)
mac("WTbiasscl",
    paste0(fmt(100 * abs(tm$bias_s_cl[lo] / tm$s0[lo]), 1), "\\pct{}"))
mac("WTbiasswr",
    paste0(fmt(100 * abs(tm$bias_s_wr[lo] / tm$s0[lo]), 1), "\\pct{}"))

# von Mises approximation (Section 6): the moment-matched loss as a factor
# over 0.3 <= rho <= 0.95, outside which the ratio measures the grid
mac("WTvmfactor",
    fmt(max((vm$l1_mom / vm$l1_cont)[vm$rho >= 0.3 & vm$rho <= 0.95]), 1))
mac("WTvmceilLone", sci(vm$l1_mom[vm$rho == 0.99], 1))

# Price of moment matching against the L1-optimal scale, quoted below the
# grid ceiling, and the concentrations where it also wins on the cdf
mac("WTvmprice", fmt(max((vm$l1_mom / vm$l1_odd)[vm$rho <= 0.97]), 1))
mac("WTvmsupFbetter", sum(vm$supF_mom <= vm$supF_odd))

# The worst case falls at a moderate concentration
mac("WTvmsupF", sci(max(vm$supF_mom), 1))
mac("WTvmsupFrho", fmt(vm$rho[which.max(vm$supF_mom)], 2))

# Wrapped normal surrogate: L1 distances and one Kolmogorov figure
mac("WTwnLtwentyone", sci(2 * max(wn$tv[wn$nu == 21]), 1))
mac("WTwnLfivesigtwo", sci(2 * wn$tv[wn$nu == 5 & wn$sigma == 2], 1))
mac("WTwnKtwentyone", sci(max(wn$kolm[wn$nu == 21]), 1))

# Termites (Section 7): interior rungs, the modal rung, and the WN end
mac("WTsitesinterior", sum(is.finite(app$nu_hat) & app$nu_hat >= 3))
mac("WTsitesfive", sum(app$nu_hat == 5))
mac("WTsiteswn", sum(is.infinite(app$nu_hat)))
mac("WTgofmin", fmt(min(app$gof_p), 3))

}

}
