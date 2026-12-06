# tables.R
# Put my estimates next to Rust's published numbers.

param_labels <- c(p0 = "&theta;<sub>30</sub>", p1 = "&theta;<sub>31</sub>",
                  p2 = "&theta;<sub>32</sub>", p3 = "&theta;<sub>33</sub>",
                  RC = "RC", theta1 = "&theta;<sub>11</sub>",
                  loglik = "Log-likelihood")

# name of one model in the fits list, e.g. "n90_g4_b0.9999"
run_key <- function(n, sample, beta) {
  return(paste0("n", n, "_g", sample, "_b", beta))
}

sample_label <- function(s) {
  return(ifelse(s == "4", paste("Group", s), paste("Groups", s)))
}

# "estimate (se)", or just the estimate when there is no se (log-likelihood)
fmt_est <- function(est, se) {
  return(ifelse(is.na(se), sprintf("%.2f", est), sprintf("%.4f<br>(%.4f)", est, se)))
}

# One panel of Table IX or X (one n and one beta).
# Rows = parameters, columns = each sample, R next to Rust.
compare_panel <- function(fits, paper, n, beta, samples = c("1-3", "4", "1-4")) {
  params <- c("RC", "theta1", "loglik")
  if (beta > 0) {
    # Rust only reports the transition probabilities when beta > 0
    p_names <- names(fits[[run_key(n, "4", beta)]]$coef)[-(1:2)]
    params  <- c(head(p_names, 4), params)
  }

  out <- tibble(Parameter = unname(param_labels[params]))
  for (s in samples) {
    f    <- fits[[run_key(n, s, beta)]]
    mine <- c(f$coef, loglik = as.numeric(f$loglik))[params]
    se   <- c(f$se, loglik = NA)[params]

    pub <- paper[paper$n == n & paper$sample == s & paper$beta == beta, ]
    pub <- pub[match(params, pub$param), ]

    out[[paste0(s, "_R")]]    <- ifelse(is.na(mine), "", fmt_est(mine, se))
    out[[paste0(s, "_Rust")]] <- ifelse(is.na(pub$est), "", fmt_est(pub$est, pub$se))
  }
  return(out)
}

# Panel C: LR test of beta = 0 (myopic) against beta = 0.9999
lr_panel <- function(fits, n, samples = c("1-3", "4", "1-4")) {
  lr <- sapply(samples, function(s) {
    2 * (fits[[run_key(n, s, 0.9999)]]$loglik - fits[[run_key(n, s, 0)]]$loglik)
  })
  out <- tibble(Sample  = sample_label(samples),
                LR      = round(as.numeric(lr), 2),
                p_value = signif(pchisq(as.numeric(lr), df = 1, lower.tail = FALSE), 2)) %>%
    rename(`p-value` = p_value)
  return(out)
}
