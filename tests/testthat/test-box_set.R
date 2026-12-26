# Small two-sample data sets: continuous, and integer ratings in two blocks
make_data <- function(seed, integer = FALSE){
  set.seed(seed)
  n <- 16
  df <- data.frame(group = rep(c(1, 2), each = n / 2),
                   block = rep(c("a", "b"), times = n / 2),
                   y1 = rnorm(n), y2 = rnorm(n), y3 = rnorm(n))
  df$y1 <- df$y1 + (df$group == 1)
  if(integer) df[c("y1", "y2", "y3")] <- round(3 + df[c("y1", "y2", "y3")])
  df
}
outcomes <- c("y1", "y2", "y3")

test_that("relabel_set keeps the group sizes within each stratum", {
  df <- make_data(1)
  perm_set <- relabel_set(df, "group", strata_col = "block", reps = 50, seed = 2)
  expect_equal(dim(perm_set), c(50, nrow(df)))
  for(b in unique(df$block)){
    treated <- rowSums(perm_set[, df$block == b] == 1)
    expect_true(all(treated == sum(df$group[df$block == b] == 1)))
  }
})

test_that("count_at_least agrees with counting line by line", {
  set.seed(3)
  x <- round(4 * rnorm(40)); k <- sample(0:4, 40, replace = TRUE)
  a <- -0.5; b <- 0.75
  by_hand <- sapply(seq_along(x), function(j)
    sum(x + a * k >= x[j] + a * k[j] & x + b * k >= x[j] + b * k[j]))
  expect_equal(count_at_least(x, k, x, k, a, b), by_hand)
})

test_that("npc_shift_p reproduces npc() for Tippett, with and without strata", {
  for(strata_col in list(NULL, "block")){
    df <- make_data(4)
    perm_set <- relabel_set(df, "group", strata_col, reps = 99, seed = 5)
    lines <- shift_lines(df, "group", outcomes, perm_set)
    for(shift in list(c(0, 0, 0), c(0.5, -0.25, 1), c(-1, 0.75, 0.125))){
      expected <- suppressWarnings(
        npc(df, "group", outcomes, alternative = "greater", shift = shift,
            strata_col = strata_col, combn = "tippett", perm_set = perm_set))
      expect_equal(npc_shift_p(lines, shift, "tippett"), expected$omnibus_p)
    }
  }
})

test_that("npc_shift_p reproduces npc() for Fisher and Liptak on continuous data", {
  df <- make_data(6)
  perm_set <- relabel_set(df, "group", reps = 99, seed = 7)
  lines <- shift_lines(df, "group", outcomes[1:2], perm_set)
  for(combn in c("fisher", "liptak")){
    expected <- suppressWarnings(
      npc(df, "group", outcomes[1:2], alternative = "greater",
          shift = c(0.5, -0.25), combn = combn, perm_set = perm_set))
    # npc() does not round the combined values, so exact ties between two
    # combinations can fall either way there; allow one relabelling
    expect_lte(abs(npc_shift_p(lines, c(0.5, -0.25), combn) - expected$omnibus_p),
               1 / 100 + 1e-12)
  }
})

test_that("box bounds hold at every point tried, for every combining function", {
  for(integer in c(FALSE, TRUE)){
    df <- make_data(8, integer)
    perm_set <- relabel_set(df, "group", strata_col = "block", reps = 199, seed = 9)
    lines <- shift_lines(df, "group", outcomes, perm_set)
    set.seed(10)
    for(combn in c("tippett", "fisher", "liptak")){
      for(trial in 1:20){
        lower <- round(runif(3, -2, 1) * 8) / 8
        upper <- lower + sample(c(0.125, 0.5, 1), 3, replace = TRUE)
        bounds <- npc_box_p(lines, lower, upper, combn)
        for(point in 1:10){
          p <- npc_shift_p(lines, runif(3, lower, upper), combn)
          expect_true(bounds[["p_low"]] <= p && p <= bounds[["p_high"]])
        }
      }
    }
  }
})

test_that("npc_box_set labels no point wrongly and tiles the starting box", {
  df <- make_data(11)
  perm_set <- relabel_set(df, "group", reps = 199, seed = 12)
  lines <- shift_lines(df, "group", outcomes[1:2], perm_set)
  for(combn in c("tippett", "fisher")){
    boxes <- npc_box_set(lines, lower = c(-2, -2), upper = c(2, 2),
                         alpha = 0.1, combn = combn, max_depth = 5)
    area <- (boxes$upper_1 - boxes$lower_1) * (boxes$upper_2 - boxes$lower_2)
    expect_equal(sum(area), 16)
    expect_true(all(c("in", "out") %in% boxes$status))

    set.seed(13)
    for(point in 1:300){
      theta <- runif(2, -2, 2)
      box <- which(boxes$lower_1 <= theta[1] & theta[1] < boxes$upper_1 &
                   boxes$lower_2 <= theta[2] & theta[2] < boxes$upper_2)
      p <- npc_shift_p(lines, theta, combn)
      if(boxes$status[box] == "in")  expect_gt(p, 0.1)
      if(boxes$status[box] == "out") expect_lte(p, 0.1)
    }
  }
})

test_that("shift_lower_bound is where the one-outcome p-value crosses the level", {
  df <- make_data(14)
  perm_set <- relabel_set(df, "group", reps = 199, seed = 15)
  lines <- shift_lines(df, "group", "y1", perm_set)
  bound <- shift_lower_bound(lines, level = 0.05)
  p_at <- function(theta) partial_p_bounds(lines, 1, theta, theta)$obs_low
  expect_gt(p_at(bound + 1e-6), 0.05)
  expect_lte(p_at(bound - 1e-6), 0.05)
})

test_that("the Tippett p-value lies between the band's bounds", {
  for(integer in c(FALSE, TRUE)){
    df <- make_data(16, integer)
    perm_set <- relabel_set(df, "group", strata_col = "block", reps = 99, seed = 17)
    lines <- shift_lines(df, "group", outcomes, perm_set)
    set.seed(18)
    for(trial in 1:300){
      theta <- round(runif(3, -3, 3) * 16) / 16
      smallest <- min(sapply(1:3, function(i)
        partial_p_bounds(lines, i, theta[i], theta[i])$obs_low))
      p <- npc_shift_p(lines, theta, "tippett")
      expect_true(smallest <= p && p <= 3 * smallest + 1 / 100 + 1e-12)
    }
  }
})

test_that("inner_corner does not change the set, only the work", {
  df <- make_data(19)
  perm_set <- relabel_set(df, "group", reps = 199, seed = 20)
  lines <- shift_lines(df, "group", outcomes[1:2], perm_set)
  band <- tippett_band(lines, 0.1)
  lower <- floor(band$outer * 8) / 8
  plain <- npc_box_set(lines, lower, lower + 2, alpha = 0.1, max_depth = 5)
  quick <- npc_box_set(lines, lower, lower + 2, alpha = 0.1, max_depth = 5,
                       inner_corner = band$inner)
  expect_equal(quick[c("lower_1", "lower_2", "upper_1", "upper_2")],
               plain[c("lower_1", "lower_2", "upper_1", "upper_2")])
  # a box may be "in" for free where the bounds alone left it undecided
  expect_true(all(quick$status == plain$status |
                  (quick$status == "in" & plain$status == "undecided")))
  expect_true(all(plain$status[1:nrow(plain)][is.na(quick$p_low)] != "out"))
})

test_that("npc_lower_end brackets the lower end of the box set", {
  df <- make_data(21)
  perm_set <- relabel_set(df, "group", reps = 199, seed = 22)
  lines <- shift_lines(df, "group", outcomes[1:2], perm_set)
  for(combn in c("tippett", "fisher")){
    boxes <- npc_box_set(lines, c(-3, -3), c(1, 1), alpha = 0.1, combn = combn,
                         max_depth = 6)
    for(outcome in 1:2){
      end <- npc_lower_end(lines, outcome, c(-3, -3), c(1, 1), alpha = 0.1,
                           combn = combn, max_depth = 6)
      side <- paste0("lower_", outcome)
      expect_equal(end[["low"]], min(boxes[[side]][boxes$status != "out"]))
      expect_equal(end[["high"]], min(boxes[[side]][boxes$status == "in"]))
    }
  }
})

test_that("npc_box_label agrees with the full box set", {
  df <- make_data(23, integer = TRUE)
  perm_set <- relabel_set(df, "group", strata_col = "block", reps = 199, seed = 24)
  lines <- shift_lines(df, "group", outcomes[1:2], perm_set)
  for(combn in c("tippett", "fisher")){
    boxes <- npc_box_set(lines, c(-2, -2), c(2, 2), alpha = 0.1, combn = combn,
                         max_depth = 5)
    set.seed(25)
    for(trial in 1:200){
      theta <- runif(2, -2, 2)
      box <- which(boxes$lower_1 <= theta[1] & theta[1] < boxes$upper_1 &
                   boxes$lower_2 <= theta[2] & theta[2] < boxes$upper_2)
      expect_equal(npc_box_label(lines, theta, c(-2, -2), c(2, 2), alpha = 0.1,
                                 combn = combn, max_depth = 5),
                   boxes$status[box])
    }
  }
})

# Two-stage stratified test, computed the long way round for one shift
two_stage_by_hand <- function(df, cols, perm_set, shift, combine){
  reps <- nrow(perm_set)
  stage_one <- sapply(seq_along(cols), function(i){
    block_p <- sapply(unique(df$block), function(b){
      rows <- df$block == b
      y <- df[[cols[i]]][rows]
      observed <- df$group[rows] == 1
      statistic <- function(treated){            # treated sum, shifted as under the null
        moved_in <- treated & !observed
        sum(y[treated]) + shift[i] * sum(moved_in)
      }
      perm <- apply(perm_set[, rows, drop = FALSE] == 1, 1, statistic)
      c((sum(perm >= statistic(observed)) + 1) / (reps + 1),
        sapply(perm, function(t) sum(perm >= t)) / (reps + 1))
    })
    combined <- round(apply(block_p, 1, combine), 9)      # row 1 is the observed labelling
    c((sum(combined[-1] >= combined[1]) + 1) / (reps + 1),
      sapply(combined[-1], function(t) sum(combined[-1] >= t)) / (reps + 1))
  })
  final <- round(apply(stage_one, 1, combine), 9)
  (sum(final[-1] >= final[1]) + 1) / (reps + 1)
}

test_that("the two-stage stratified p-value matches a direct computation", {
  for(integer in c(FALSE, TRUE)){
    df <- make_data(26, integer)
    perm_set <- relabel_set(df, "group", strata_col = "block", reps = 99, seed = 27)
    lines <- strata_lines(df, "group", outcomes, "block", perm_set)
    for(shift in list(c(0, 0, 0), c(0.5, -0.25, 1), c(-1, 0.75, 0.125))){
      expect_equal(npc_shift_p(lines, shift, "tippett"),
                   two_stage_by_hand(df, outcomes, perm_set, shift, function(p) 1 - min(p)))
      expect_equal(npc_shift_p(lines, shift, "fisher"),
                   two_stage_by_hand(df, outcomes, perm_set, shift, function(p) -2 * sum(log(p))))
    }
  }
})

test_that("two-stage box bounds hold and labels agree with the box set", {
  df <- make_data(28, integer = TRUE)
  perm_set <- relabel_set(df, "group", strata_col = "block", reps = 199, seed = 29)
  lines <- strata_lines(df, "group", outcomes[1:2], "block", perm_set)
  set.seed(30)
  for(combn in c("tippett", "fisher")){
    for(trial in 1:15){
      lower <- round(runif(2, -2, 1) * 8) / 8
      upper <- lower + sample(c(0.125, 0.5, 1), 2, replace = TRUE)
      bounds <- npc_box_p(lines, lower, upper, combn)
      for(point in 1:8){
        p <- npc_shift_p(lines, runif(2, lower, upper), combn)
        expect_true(bounds[["p_low"]] <= p && p <= bounds[["p_high"]])
      }
    }
    boxes <- npc_box_set(lines, c(-2, -2), c(2, 2), alpha = 0.1, combn = combn, max_depth = 4)
    expect_true(all(c("in", "out") %in% boxes$status))
    for(trial in 1:60){
      theta <- runif(2, -2, 2)
      box <- which(boxes$lower_1 <= theta[1] & theta[1] < boxes$upper_1 &
                   boxes$lower_2 <= theta[2] & theta[2] < boxes$upper_2)
      p <- npc_shift_p(lines, theta, combn)
      if(boxes$status[box] == "in")  expect_gt(p, 0.1)
      if(boxes$status[box] == "out") expect_lte(p, 0.1)
      expect_equal(npc_box_label(lines, theta, c(-2, -2), c(2, 2), 0.1, combn, 4), boxes$status[box])
    }
  }
})

# A list of treated-unit strings such as "124" as a matrix of relabellings
labellings <- function(treated_units, n, treated = "t", control = "c")
  t(sapply(treated_units, function(units){
    group <- rep(control, n)
    group[as.integer(strsplit(units, "")[[1]])] <- treated
    group
  }, USE.NAMES = FALSE))

test_that("a relabelling equal to the observed labelling ties with it exactly", {
  # smallest case: the only relabelling is the observed labelling
  df <- data.frame(g = c(1, 1, 1, 2), y = c(0.1, 0.4, 0.1, 0))
  lines <- shift_lines(df, "g", "y", matrix(df$g, nrow = 1))
  expect_true(lines$sums[1, 1] == lines$obs[1])

  # continuous data, 5 v 5: the observed labelling is drawn among the 199
  set.seed(9)
  df <- data.frame(group = rep(c("t", "c"), each = 5),
                   y1 = rnorm(10) + rep(1:0, each = 5),
                   y2 = rnorm(10) + rep(1:0, each = 5))
  perm_set <- relabel_set(df, "group", reps = 199)
  lines <- shift_lines(df, "group", c("y1", "y2"), perm_set, "t")
  expect_true(any(lines$moved == 0))
  expected <- suppressWarnings(
    npc(df, "group", c("y1", "y2"), shift = c(1, 1), combn = "tippett", perm_set = perm_set))
  expect_equal(npc_shift_p(lines, c(1, 1), "tippett"), expected$omnibus_p)
  expect_equal(npc_shift_p(lines, c(1, 1), "tippett"), 0.125)
})

test_that("the two-stage p-value is right when strata are often left unchanged", {
  # 6 blocks of 3 treated + 1 control: most relabellings leave a block as it was
  set.seed(31)
  df <- data.frame(group = rep(c(1, 1, 1, 2), 6), block = rep(1:6, each = 4),
                   y1 = rnorm(24), y2 = rnorm(24))
  perm_set <- relabel_set(df, "group", "block", reps = 99, seed = 31)
  lines <- strata_lines(df, "group", c("y1", "y2"), "block", perm_set)
  by_hand <- two_stage_by_hand(df, c("y1", "y2"), perm_set, c(0, 0),
                               function(p) -2 * sum(log(p)))
  expect_equal(npc_shift_p(lines, c(0, 0), "fisher"), by_hand)
  expect_equal(npc_shift_p(lines, c(0, 0), "fisher"), 0.93)
})

test_that("bad inputs are refused", {
  df <- make_data(32)
  perm_set <- relabel_set(df, "group", strata_col = "block", reps = 19, seed = 33)
  lines <- shift_lines(df, "group", outcomes[1:2], perm_set)
  by_block <- strata_lines(df, "group", outcomes[1:2], "block", perm_set)

  expect_error(npc_box_p(lines, c(0, 0), c(1, -1)))                  # lower > upper
  expect_error(npc_box_set(lines, c(0, 0), c(1, 1), combn = "fisher",
                           inner_corner = c(0, 0)), "tippett")
  expect_error(shift_lower_bound(by_block), "strata_lines")
  expect_error(tippett_band(by_block), "strata_lines")

  # a relabelling with a different number of treated units
  perm_set[1, ] <- 1
  expect_error(shift_lines(df, "group", outcomes[1:2], perm_set))
  # relabellings not made within strata
  loose <- relabel_set(df, "group", reps = 19, seed = 34)
  expect_error(strata_lines(df, "group", outcomes[1:2], "block", loose))
})

test_that("shift_lower_bound is right when level * (N + 1) is a whole number", {
  df <- make_data(35, integer = TRUE)
  perm_set <- relabel_set(df, "group", reps = 99, seed = 36)
  lines <- shift_lines(df, "group", "y1", perm_set)
  for(level in c(0.29, 0.57, 0.58, 0.05)){               # 0.29 * 100 < 29 in doubles
    bound <- shift_lower_bound(lines, level)
    expect_gt(npc_partial_p(lines, bound), level)
    expect_lte(npc_partial_p(lines, bound - 1e-6), level)
  }
})
