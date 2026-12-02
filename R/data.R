# =============================================================================
# data.R -- read Rust's raw bus files and build the estimation panel
#
# R port of Rust's STORDAT.GPR (NFXP archive, Oct 2000), cross-checked against
# econirl's `load_stordat_group4_panel()` (Python).
# =============================================================================

# The 8 bus groups in the Madison Metro data (raw_data/README).
bus_groups <- data.frame(
  group = 1:8,
  file  = c("g870.asc", "rt50.asc", "t8h203.asc", "a530875.asc",
            "a530872.asc", "a452372.asc", "a452374.asc", "a530874.asc"),
  n_bus = c(15, 4, 48, 37, 18, 18, 10, 12),
  model = c("1983 Grumman 870", "1981 Chance RT-50", "1979 GMC T8H203",
            "1975 GMC A5308", "1972 GMC A5308", "1972 GMC A4523",
            "1974 GMC A4523", "1974 GMC A5308")
)

## ---- read-raw ----
# Each .asc file is one long column: a (months + 11) x n_bus matrix stacked
# bus by bus. Rows 1-11 are a header (row 6 = odometer at 1st replacement,
# row 9 = odometer at 2nd replacement); rows 12+ are monthly odometer readings.
read_bus_group <- function(g, dir = "raw_data") {
  v <- scan(file.path(dir, bus_groups$file[g]), quiet = TRUE)
  matrix(v, ncol = bus_groups$n_bus[g])          # one column per bus
}

## ---- discretize ----
# Turn one group's raw matrix into (bus, month, x, d, dx) rows.
#   x  : discretized mileage since last replacement, state index 1..n
#   d  : 1 if the engine is replaced this month
#   dx : discretized mileage increment into this month (0, 1, 2, ...)
# rounding = "ceiling" reproduces Rust's original code (and his tables);
# "floor" is the correction proposed by Ferrall (2023).
discretize_group <- function(raw, g, n = 90, omax = 450000,
                             rounding = c("ceiling", "floor")) {
  rounding <- match.arg(rounding)
  odo <- raw[12:nrow(raw), , drop = FALSE]
  ov1 <- matrix(raw[6, ], nrow(odo), ncol(odo), byrow = TRUE)
  ov2 <- matrix(raw[9, ], nrow(odo), ncol(odo), byrow = TRUE)

  # number of engine replacements so far (0, 1, 2) and mileage since the last one
  n_rep <- (odo >= ov1 & ov1 > 0) + (odo >= ov2 & ov2 > 0)
  miles <- odo - ov1 * (n_rep == 1) - ov2 * (n_rep == 2)

  x  <- if (rounding == "ceiling") ceiling(n * miles / omax) else floor(n * miles / omax) + 1
  TT <- nrow(x)
  d  <- rbind(diff(n_rep), 0)                        # replaced between t and t+1
  dx <- x[-1, ] - x[-TT, ] + (x[-TT, ] - (rounding == "floor")) * d[-TT, ]

  keep <- 2:TT                                       # STORDAT drops the first month
  data.frame(group = g,
             bus   = rep(sprintf("%d-%02d", g, seq_len(ncol(odo))), each = length(keep)),
             month = rep(keep, ncol(odo)),
             miles = as.vector(miles[keep, ]),
             x     = as.vector(x[keep, ]),
             d     = as.vector(d[keep, ]),
             dx    = as.vector(dx))
}

## ---- pool ----
# Pool several groups, e.g. load_bus_data(4) or load_bus_data(1:4).
load_bus_data <- function(groups, n = 90, ...) {
  do.call(rbind, lapply(groups, function(g)
    discretize_group(read_bus_group(g), g, n = n, ...)))
}
