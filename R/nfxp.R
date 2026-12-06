# nfxp.R
# Rust (1987) nested fixed point (NFXP) estimator.
#
# Each month the manager keeps (i = 0) or replaces (i = 1) the engine:
#   u(x, keep)    = -c(x),          c(x) = 0.001 * theta1 * (x - 1)
#   u(x, replace) = -RC - c(1)      (mileage goes back to state 1)
# plus extreme value shocks. If kept, mileage moves up j bins with prob p[j + 1].
#
# inner loop: solve EV = T(EV) (contraction steps, then Newton-Kantorovich)
# outer loop: maximize the likelihood with BHHH (maxLik package)
# Based on Rust's GAUSS code (CONTRACT.G, E.G, FFXP.G, EVAL.G).

pacman::p_load(maxLik)

## ---- transition ----
# n x n transition matrix when the engine is kept.
# The last state n is absorbing, so anything past n stays at n.
transition_matrix <- function(p, n) {
  P <- matrix(0, n, n)
  for (i in 1:n) {
    for (j in 1:length(p)) {
      col <- min(i + j - 1, n)
      P[i, col] <- P[i, col] + p[j]
    }
  }
  return(P)
}

## ---- bellman ----
# Bellman operator T(EV), and the probability of keeping the engine
bellman <- function(ev, cost, RC, beta, P) {
  v_keep <- -cost + beta * ev
  v_repl <- -RC - cost[1] + beta * ev[1]
  # log-sum-exp: take out the max first so exp() does not blow up
  m <- pmax(v_keep, v_repl)
  logsum <- m + log(exp(v_keep - m) + exp(v_repl - m))
  ev_new <- as.vector(P %*% logsum)
  p_keep <- 1 / (1 + exp(v_repl - v_keep))
  return(list(ev = ev_new, p_keep = p_keep))
}

## ---- solve-ev ----
# Solve the fixed point EV = T(EV)
solve_ev <- function(cost, RC, beta, P, ev = rep(0, nrow(P)), tol = 1e-12) {
  n <- nrow(P)
  if (beta == 0) {
    return(bellman(ev, cost, RC, beta, P))   # myopic: nothing to solve
  }
  # step 1: 50 contraction steps
  for (k in 1:50) {
    ev <- bellman(ev, cost, RC, beta, P)$ev
  }
  # step 2: Newton-Kantorovich steps, EV <- EV - (I - T')^(-1) (EV - T(EV))
  for (k in 1:50) {
    b <- bellman(ev, cost, RC, beta, P)
    # derivative of T: beta * P * diag(p_keep), plus the replace part in column 1
    dT <- beta * P %*% diag(b$p_keep)
    dT[, 1] <- dT[, 1] + beta * as.vector(P %*% (1 - b$p_keep))
    ev_new <- ev - solve(diag(n) - dT, ev - b$ev)
    change <- max(abs(ev_new - ev))
    ev <- ev_new
    if (change < tol) break
  }
  out <- bellman(ev, cost, RC, beta, P)
  out$ev_fp <- ev
  return(out)
}

## ---- loglik ----
# Log-likelihood of every observation (BHHH in maxLik needs one value per obs).
#   full = FALSE: partial likelihood, theta = (RC, theta1), p fixed at p_fixed
#   full = TRUE : full likelihood, theta = (RC, theta1, p0, p1, ...)
#   (maxLik does not allow an argument called beta here, so it is called discount)
nfxp_loglik <- function(theta, data, n_states, discount, p_fixed, full = FALSE) {
  if (full) {
    p <- theta[-(1:2)]
    p <- c(p, 1 - sum(p))     # the last p is 1 minus the others
  } else {
    p <- p_fixed
  }
  if (any(p <= 0)) {
    return(rep(NA, nrow(data)))
  }
  cost <- 0.001 * theta[2] * (0:(n_states - 1))
  sol  <- solve_ev(cost, theta[1], discount, transition_matrix(p, n_states))
  pk   <- sol$p_keep[data$x]
  ll   <- ifelse(data$d == 1, log(1 - pk), log(pk))
  if (full) {
    ll <- ll + log(p[data$dx + 1])
  }
  return(ll)
}

## ---- estimator ----
# Rust's three stages:
#   1. p = share of each mileage increment
#   2. (RC, theta1) by partial likelihood, p fixed
#   3. everything by full likelihood, starting from stages 1-2 (BHHH std. errors)
bhhh_control <- list(reltol = 1e-14, tol = 1e-12, gradtol = 1e-7, iterlim = 1000)

estimate_nfxp <- function(data, n = 90, beta = 0.9999, start = c(RC = 10, theta1 = 2)) {
  # stage 1
  J <- max(data$dx) + 1
  p_hat <- rep(0, J)
  for (j in 1:J) {
    p_hat[j] <- mean(data$dx == j - 1)
  }

  # stage 2
  fit2 <- maxLik(nfxp_loglik, start = start, method = "BHHH", control = bhhh_control,
                 data = data, n_states = n, discount = beta, p_fixed = p_hat, full = FALSE)

  # stage 3
  start3 <- c(coef(fit2), p_hat[-J])
  names(start3) <- c("RC", "theta1", paste0("p", 0:(J - 2)))
  fit3 <- maxLik(nfxp_loglik, start = start3, method = "BHHH", control = bhhh_control,
                 data = data, n_states = n, discount = beta, p_fixed = p_hat, full = TRUE)

  est <- coef(fit3)
  result <- list(beta = beta, n = n, nobs = nrow(data),
                 coef = est, se = stdEr(fit3),
                 loglik = logLik(fit3),
                 p_stage1 = p_hat,
                 loglik_stage1 = sum(log(p_hat[data$dx + 1])),
                 hazard = fitted_hazard(est, n, beta),
                 converged = fit3$code %in% c(1, 2, 8))   # 8 = relative tolerance reached
  return(result)
}

## ---- hazard ----
# P(replace | x) implied by the estimates (for Figure 3)
fitted_hazard <- function(est, n, beta) {
  p <- c(est[-(1:2)], 1 - sum(est[-(1:2)]))
  cost <- 0.001 * est[2] * (0:(n - 1))
  sol <- solve_ev(cost, est[1], beta, transition_matrix(p, n))
  return(1 - sol$p_keep)
}
