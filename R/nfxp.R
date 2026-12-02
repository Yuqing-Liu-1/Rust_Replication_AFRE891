# =============================================================================
# nfxp.R -- Rust's (1987) nested fixed point (NFXP) maximum likelihood
#
# Model: each month the manager keeps (i = 0) or replaces (i = 1) the engine.
#   u(x, keep)    = -c(x)            c(x) = 0.001 * theta1 * (x - 1)
#   u(x, replace) = -RC - c(1)       (replacement resets mileage to state 1)
# plus i.i.d. type-I extreme value shocks. Mileage moves up by j = 0, 1, ...
# bins with probability p[j + 1]; the top state n is absorbing.
#
# Inner loop : solve EV = T(EV) with successive approximations, then
#              Newton-Kantorovich steps (Rust's "polyalgorithm", FFXP.G).
# Outer loop : BHHH on the log-likelihood (maxLik package).
# References : Rust's GAUSS code (CONTRACT.G, E.G, FFXP.G, EVAL.G) and the
#              Python ports in ruspy and econirl.
# =============================================================================

library(maxLik)

# --- 1. Building blocks --------------------------------------------------------

## ---- transition ----
# n x n mileage transition matrix for "keep"; mass past state n piles up at n.
transition_matrix <- function(p, n) {
  P <- matrix(0, n, n)
  for (j in seq_along(p)) {
    idx <- cbind(1:n, pmin(1:n + j - 1, n))
    P[idx] <- P[idx] + p[j]
  }
  P
}

## ---- bellman ----
# Bellman operator T(EV) and the probability of keeping the engine.
bellman <- function(ev, cost, RC, beta, P) {
  v_keep <- -cost + beta * ev
  v_repl <- -RC - cost[1] + beta * ev[1]
  m      <- pmax(v_keep, v_repl)                        # log-sum-exp, stable
  logsum <- m + log(exp(v_keep - m) + exp(v_repl - m))
  list(ev = drop(P %*% logsum), p_keep = plogis(v_keep - v_repl))
}

## ---- solve-ev ----
# Solve the fixed point EV = T(EV).
solve_ev <- function(cost, RC, beta, P, ev = numeric(nrow(P)),
                     tol = 1e-12, n_sa = 50, max_nk = 50) {
  n <- nrow(P)
  if (beta == 0) return(bellman(ev, cost, RC, 0, P))
  for (k in seq_len(n_sa)) ev <- bellman(ev, cost, RC, beta, P)$ev   # contraction steps
  for (k in seq_len(max_nk)) {                                      # Newton-Kantorovich
    b  <- bellman(ev, cost, RC, beta, P)
    # Frechet derivative of T: beta * [P diag(p_keep) + (P (1 - p_keep)) e_1']
    dT <- beta * sweep(P, 2, b$p_keep, "*")
    dT[, 1] <- dT[, 1] + beta * drop(P %*% (1 - b$p_keep))
    ev_new <- ev - solve(diag(n) - dT, ev - b$ev)
    done   <- max(abs(ev_new - ev)) < tol
    ev <- ev_new
    if (done) break
  }
  c(bellman(ev, cost, RC, beta, P), list(ev_fp = ev))
}

# --- 2. Likelihood --------------------------------------------------------------

## ---- loglik ----
# Returns a function theta -> vector of per-observation log-likelihoods
# (maxLik's BHHH method needs the per-observation contributions).
#   full = FALSE : partial likelihood, theta = (RC, theta1), p held fixed
#   full = TRUE  : full likelihood,    theta = (RC, theta1, p_0, ..., p_{J-2})
make_loglik <- function(data, n, beta, p_fixed, full = FALSE) {
  ev_cache <- numeric(n)                  # warm start across outer iterations
  function(theta) {
    p <- if (full) c(theta[-(1:2)], 1 - sum(theta[-(1:2)])) else p_fixed
    if (any(p <= 0)) return(rep(NA_real_, nrow(data)))
    cost <- 0.001 * theta[2] * (0:(n - 1))
    sol  <- solve_ev(cost, theta[1], beta, transition_matrix(p, n), ev = ev_cache)
    if (beta > 0) ev_cache <<- sol$ev_fp
    pk <- sol$p_keep[data$x]
    ll <- ifelse(data$d == 1, log(1 - pk), log(pk))
    if (full) ll <- ll + log(p[data$dx + 1])
    ll
  }
}

# --- 3. Rust's three-stage estimator --------------------------------------------

## ---- estimator ----
# Stage 1: p from mileage increments.  Stage 2: (RC, theta1) by partial ML.
# Stage 3: full ML over (RC, theta1, p) starting from stages 1-2; BHHH SEs.
bhhh_control <- list(reltol = 1e-14, tol = 1e-12, gradtol = 1e-7, iterlim = 1000)

estimate_nfxp <- function(data, n = 90, beta = 0.9999, start = c(RC = 10, theta1 = 2)) {
  J     <- max(data$dx) + 1
  p_hat <- tabulate(data$dx + 1, nbins = J) / nrow(data)

  stage2 <- maxLik(make_loglik(data, n, beta, p_hat), start = start,
                   method = "BHHH", control = bhhh_control)

  start3 <- c(coef(stage2), setNames(p_hat[-J], paste0("p", 0:(J - 2))))
  stage3 <- maxLik(make_loglik(data, n, beta, p_hat, full = TRUE), start = start3,
                   method = "BHHH", control = bhhh_control)

  est <- coef(stage3)
  list(beta = beta, n = n, nobs = nrow(data),
       coef = est, se = stdEr(stage3),
       loglik = logLik(stage3), p_stage1 = p_hat,
       loglik_stage1 = sum(log(p_hat[data$dx + 1])),
       hazard = fitted_hazard(est, n, beta),
       converged = stage3$code %in% c(1, 2, 8))   # 8 = relative tolerance reached
}

## ---- hazard ----
# Model-implied replacement probability P(replace | x) at the estimates.
fitted_hazard <- function(est, n, beta) {
  p   <- c(est[-(1:2)], 1 - sum(est[-(1:2)]))
  sol <- solve_ev(0.001 * est[2] * (0:(n - 1)), est[1], beta, transition_matrix(p, n))
  1 - sol$p_keep
}
