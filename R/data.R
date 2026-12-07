# data.R
# Read Rust's raw bus files and make the estimation panel.(STORDAT.GRP)
pacman::p_load(tidyverse)

# the 8 bus groups 
bus_groups <- tibble(
  group = 1:8,
  file  = c("g870.asc", "rt50.asc", "t8h203.asc", "a530875.asc",
            "a530872.asc", "a452372.asc", "a452374.asc", "a530874.asc"),
  n_bus = c(15, 4, 48, 37, 18, 18, 10, 12),
  model = c("1983 Grumman 870", "1981 Chance RT-50", "1979 GMC T8H203",
            "1975 GMC A5308", "1972 GMC A5308", "1972 GMC A4523",
            "1974 GMC A4523", "1974 GMC A5308")
)

## ---- read-raw ----
# Each .asc file is one long column. It is really a matrix stacked bus by bus, so I turn it back into a matrix with one column per bus.
read_bus_group <- function(g, dir = "raw_data") {
  v <- scan(file.path(dir, bus_groups$file[g]), quiet = TRUE)
  raw <- matrix(v, ncol = bus_groups$n_bus[g])
  return(raw)
}

## ---- discretize ----
# From the raw matrix to one row per bus-month:
discretize_group <- function(raw, g, n = 90, omax = 450000, rounding = "ceiling") {
  T_months <- nrow(raw) - 11

  df <- tibble(bus   = rep(1:ncol(raw), each = T_months),
               month = rep(1:T_months, ncol(raw)),
               odo   = as.vector(raw[12:nrow(raw), ]),
               ov1   = rep(raw[6, ], each = T_months),
               ov2   = rep(raw[9, ], each = T_months))

  df <- df %>%
    mutate(n_rep = (odo >= ov1 & ov1 > 0) + (odo >= ov2 & ov2 > 0),   # replacements so far
           miles = case_when(n_rep == 1 ~ odo - ov1,
                             n_rep == 2 ~ odo - ov2,
                             TRUE ~ odo))

  if (rounding == "ceiling") {
    df <- df %>% mutate(x = ceiling(n * miles / omax))
  } else {
    df <- df %>% mutate(x = floor(n * miles / omax) + 1)
  }

  df <- df %>%
    group_by(bus) %>%
    mutate(d  = lead(n_rep) - n_rep,
           d  = ifelse(is.na(d), 0, d),
           dx = x - lag(x) + (lag(x) - (rounding == "floor")) * lag(d)) %>%
    ungroup() %>%
    filter(month > 1) %>%                  # STORDAT drops the first month
    mutate(group = g,
           bus   = sprintf("%d-%02d", g, bus)) %>%
    select(group, bus, month, miles, x, d, dx)

  return(df)
}

## ---- pool ----
# Stack several groups, e.g. load_bus_data(4) or load_bus_data(1:4)
load_bus_data <- function(groups, n = 90, ...) {
  panel <- map(groups, function(g) discretize_group(read_bus_group(g), g, n = n, ...)) %>%
    list_rbind()
  return(panel)
}
