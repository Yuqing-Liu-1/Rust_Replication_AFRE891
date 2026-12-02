# =============================================================================
# tables.R -- put our estimates next to Rust's published numbers
# =============================================================================

param_labels <- c(p0 = "&theta;<sub>30</sub>", p1 = "&theta;<sub>31</sub>",
                  p2 = "&theta;<sub>32</sub>", p3 = "&theta;<sub>33</sub>",
                  RC = "RC", theta1 = "&theta;<sub>11</sub>",
                  loglik = "Log-likelihood")

run_key <- function(n, sample, beta) sprintf("n%d_g%s_b%g", n, sample, beta)

sample_label <- function(s) paste(ifelse(s == "4", "Group", "Groups"), s)

fmt_est <- function(est, se) {
  ifelse(is.na(se), sprintf("%.2f", est), sprintf("%.4f<br>(%.4f)", est, se))
}

# One panel (fixed n and beta): rows = parameters, columns = sample x {R, Rust}.
compare_panel <- function(fits, paper, n, beta, samples = c("1-3", "4", "1-4")) {
  params <- c("RC", "theta1", "loglik")
  if (beta > 0) {   # Rust reports the transition parameters only in the beta > 0 panel
    p_names <- grep("^p", names(fits[[run_key(n, "4", beta)]]$coef), value = TRUE)
    params  <- c(head(p_names, 4), params)
  }
  out <- data.frame(Parameter = param_labels[params], row.names = NULL)
  for (s in samples) {
    f    <- fits[[run_key(n, s, beta)]]
    ours <- c(f$coef, loglik = as.numeric(f$loglik))[params]
    se   <- c(f$se, loglik = NA)[params]
    pub  <- paper[paper$n == n & paper$sample == s & paper$beta == beta, ]
    pub  <- pub[match(params, pub$param), ]
    out[[paste0(s, "_R")]]    <- ifelse(is.na(ours), "", fmt_est(ours, se))
    out[[paste0(s, "_Rust")]] <- ifelse(is.na(pub$est), "", fmt_est(pub$est, pub$se))
  }
  out
}

# Panel C: likelihood-ratio test of beta = 0 (myopia) against beta = 0.9999.
lr_panel <- function(fits, n, samples = c("1-3", "4", "1-4")) {
  lr <- sapply(samples, function(s)
    2 * (fits[[run_key(n, s, 0.9999)]]$loglik - fits[[run_key(n, s, 0)]]$loglik))
  data.frame(Sample = sample_label(samples), LR = round(lr, 2),
             `p-value` = signif(pchisq(lr, df = 1, lower.tail = FALSE), 2),
             check.names = FALSE, row.names = NULL)
}
