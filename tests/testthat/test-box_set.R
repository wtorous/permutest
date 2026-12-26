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
  expect_equal(count_at_least(slope_groups(x, k), x, k, a, b), by_hand)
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
      expect_equal(npc_shift_p(lines, shift, "tippett", rule = "package"),
                   expected$omnibus_p)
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
    expect_lte(abs(npc_shift_p(lines, c(0.5, -0.25), combn, rule = "package") -
                     expected$omnibus_p),
               1 / 100 + 1e-12)
  }
})

test_that("box bounds hold at every point tried, for every combining function", {
  for(integer in c(FALSE, TRUE)){
    df <- make_data(8, integer)
    perm_set <- relabel_set(df, "group", strata_col = "block", reps = 199, seed = 9)
    lines <- shift_lines(df, "group", outcomes, perm_set)
    set.seed(10)
    for(rule in c("textbook", "package")) for(combn in c("tippett", "fisher", "liptak")){
      for(trial in 1:20){
        lower <- round(runif(3, -2, 1) * 8) / 8
        upper <- lower + sample(c(0.125, 0.5, 1), 3, replace = TRUE)
        bounds <- npc_box_p(lines, lower, upper, combn, rule = rule)
        for(point in 1:10){
          p <- npc_shift_p(lines, runif(3, lower, upper), combn, rule)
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
      p <- npc_shift_p(lines, theta, "tippett")                  # textbook rule
      expect_true(smallest <= p && p <= 3 * smallest + 1e-12)
      p <- npc_shift_p(lines, theta, "tippett", rule = "package")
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
two_stage_by_hand <- function(df, cols, perm_set, shift, combine, rule = "package"){
  reps <- nrow(perm_set)
  # textbook rule: the observed value also counts in a relabelling's rank
  also <- function(observed_value, t) if(rule == "textbook") observed_value >= t else 0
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
        sapply(perm, function(t) sum(perm >= t) + also(statistic(observed), t)) / (reps + 1))
    })
    combined <- round(apply(block_p, 1, combine), 9)      # row 1 is the observed labelling
    c((sum(combined[-1] >= combined[1]) + 1) / (reps + 1),
      sapply(combined[-1], function(t) sum(combined[-1] >= t) + also(combined[1], t)) / (reps + 1))
  })
  final <- round(apply(stage_one, 1, combine), 9)
  (sum(final[-1] >= final[1]) + 1) / (reps + 1)
}

test_that("the two-stage stratified p-value matches a direct computation", {
  for(integer in c(FALSE, TRUE)){
    df <- make_data(26, integer)
    perm_set <- relabel_set(df, "group", strata_col = "block", reps = 99, seed = 27)
    lines <- strata_lines(df, "group", outcomes, "block", perm_set)
    for(rule in c("textbook", "package")){
      for(shift in list(c(0, 0, 0), c(0.5, -0.25, 1), c(-1, 0.75, 0.125))){
        expect_equal(npc_shift_p(lines, shift, "tippett", rule),
                     two_stage_by_hand(df, outcomes, perm_set, shift,
                                       function(p) 1 - min(p), rule))
        expect_equal(npc_shift_p(lines, shift, "fisher", rule),
                     two_stage_by_hand(df, outcomes, perm_set, shift,
                                       function(p) -2 * sum(log(p)), rule))
      }
    }
  }
})

test_that("two-stage box bounds hold and labels agree with the box set", {
  df <- make_data(28, integer = TRUE)
  perm_set <- relabel_set(df, "group", strata_col = "block", reps = 199, seed = 29)
  lines <- strata_lines(df, "group", outcomes[1:2], "block", perm_set)
  set.seed(30)
  for(combn in c("tippett", "fisher")){
    for(rule in c("textbook", "package")) for(trial in 1:15){
      lower <- round(runif(2, -2, 1) * 8) / 8
      upper <- lower + sample(c(0.125, 0.5, 1), 2, replace = TRUE)
      bounds <- npc_box_p(lines, lower, upper, combn, rule = rule)
      for(point in 1:8){
        # some points on the faces and corners of the box
        theta <- ifelse(runif(2) < 0.3, sample(c(lower, upper), 2), runif(2, lower, upper))
        theta <- pmin(pmax(theta, lower), upper)
        p <- npc_shift_p(lines, theta, combn, rule)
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
  expect_equal(npc_shift_p(lines, c(1, 1), "tippett", rule = "package"), expected$omnibus_p)
  expect_equal(npc_shift_p(lines, c(1, 1), "tippett", rule = "package"), 0.125)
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
  expect_equal(npc_shift_p(lines, c(0, 0), "fisher", rule = "package"), by_hand)
  expect_equal(npc_shift_p(lines, c(0, 0), "fisher", rule = "package"), 0.93)
  expect_equal(npc_shift_p(lines, c(0, 0), "fisher", rule = "textbook"),
               two_stage_by_hand(df, c("y1", "y2"), perm_set, c(0, 0),
                                 function(p) -2 * sum(log(p)), "textbook"))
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


# ---------------------------------------------------------------------------
# The two counting rules

# NPC p-value straight from the definition, without lines. Row 1 of every
# matrix is the observed labelling.
npc_by_hand <- function(df, cols, perm_set, shift, combn, rule, treatment_value = 1){
  observed <- df$group == treatment_value
  labellings <- rbind(observed, perm_set == treatment_value)
  reps <- nrow(perm_set)
  partial <- sapply(seq_along(cols), function(i){
    y <- df[[cols[i]]]
    statistic <- apply(labellings, 1, function(treated)
      sum(y[treated]) + shift[i] * sum(treated & !observed))
    if(rule == "textbook"){          # every labelling ranked among all N + 1
      count <- sapply(statistic, function(t) sum(statistic >= t))
    } else {                         # relabellings ranked among themselves
      count <- sapply(statistic, function(t) sum(statistic[-1] >= t))
      count[1] <- count[1] + 1
    }
    count / (reps + 1)
  })
  combined <- round(apply(matrix(partial, reps + 1), 1, switch(combn,
    tippett = function(p) 1 - min(p),
    fisher  = function(p) -2 * sum(log(p)),
    liptak  = function(p) sum(qnorm(1 - p)))), 9)
  sum(combined >= combined[1]) / (reps + 1)
}

# Small designs with ties of every kind: continuous (on a grid of 1/64, so
# that sums are exact), integer, and binary outcomes
tie_data <- function(seed, kind){
  set.seed(seed)
  n <- 10
  df <- data.frame(group = rep(c(1, 2), each = n / 2))
  draw <- switch(kind,
                 continuous = function() round(rnorm(n) * 64) / 64,
                 integer    = function() sample(1:5, n, replace = TRUE),
                 binary     = function() rbinom(n, 1, 0.5))
  df$y1 <- draw() + (df$group == 1)
  df$y2 <- draw()
  df
}

test_that("both rules give the p-value of the definition", {
  for(kind in c("continuous", "integer", "binary")){
    df <- tie_data(40, kind)
    drawn <- relabel_set(df, "group", reps = 59, seed = 41)
    with_identity <- rbind(drawn[1:30, ], df$group, drawn[31:59, ], drawn[1:2, ])
    for(perm_set in list(drawn, with_identity)){
      lines <- shift_lines(df, "group", c("y1", "y2"), perm_set)
      for(rule in c("textbook", "package")) for(combn in c("tippett", "fisher", "liptak")){
        for(shift in list(c(0, 0), c(1, 0), c(0.5, -0.25), c(-1, 2), c(1.375, 0.125))){
          expect_equal(npc_shift_p(lines, shift, combn, rule),
                       npc_by_hand(df, c("y1", "y2"), perm_set, shift, combn, rule))
        }
      }
    }
  }
})

test_that("the textbook p-value is never above the package one", {
  df <- tie_data(42, "integer")
  lines <- shift_lines(df, "group", c("y1", "y2"),
                       relabel_set(df, "group", reps = 99, seed = 43))
  set.seed(44)
  for(combn in c("tippett", "fisher", "liptak")) for(trial in 1:100){
    shift <- round(runif(2, -3, 3) * 8) / 8
    expect_lte(npc_shift_p(lines, shift, combn, "textbook"),
               npc_shift_p(lines, shift, combn, "package"))
  }
})

# Every labelling of n units with n_treated treated, as a perm_set
all_labellings <- function(n, n_treated){
  treated <- utils::combn(n, n_treated)
  perm_set <- matrix(2, ncol(treated), n)
  perm_set[cbind(rep(seq_len(ncol(treated)), each = n_treated), as.vector(treated))] <- 1
  perm_set
}

# Shifts in [a, b] at which two lines of outcome i meet (the observed line included)
meeting_points <- function(lines, i, a, b){
  x <- c(lines$obs[i], lines$sums[, i])
  k <- c(0, lines$moved)
  steeper <- outer(k, k, "-") > 0
  points <- (-outer(x, x, "-") / outer(k, k, "-"))[steeper]
  unique(points[points >= a & points <= b])
}

test_that("box bounds hold on faces, corners and where lines meet", {
  df <- tie_data(45, "integer")
  # every labelling, so the observed one and many exact ties are there
  lines <- shift_lines(df, "group", c("y1", "y2"), all_labellings(10, 5))
  set.seed(46)
  for(rule in c("textbook", "package")) for(combn in c("tippett", "fisher", "liptak")){
    for(trial in 1:12){
      lower <- round(runif(2, -2, 2) * 4) / 4
      upper <- lower + sample(c(0, 0.25, 1), 2, replace = TRUE)
      bounds <- npc_box_p(lines, lower, upper, combn, rule = rule)
      expect_lte(bounds[["p_low"]], bounds[["p_high"]])
      for(point in 1:12){
        theta <- sapply(1:2, function(i){
          special <- c(lower[i], upper[i], meeting_points(lines, i, lower[i], upper[i]))
          if(runif(1) < 0.7) special[sample.int(length(special), 1)]
          else runif(1, lower[i], upper[i])
        })
        p <- npc_shift_p(lines, theta, combn, rule)
        expect_true(bounds[["p_low"]] <= p && p <= bounds[["p_high"]])
      }
    }
  }
})

test_that("box sets and labels are right on box edges, under both rules", {
  df <- tie_data(47, "integer")
  lines <- shift_lines(df, "group", c("y1", "y2"), all_labellings(10, 5))
  set.seed(48)
  for(rule in c("textbook", "package")) for(combn in c("tippett", "fisher")){
    boxes <- npc_box_set(lines, c(-2, -2), c(2, 2), alpha = 0.1, combn = combn,
                         max_depth = 4, rule = rule)
    expect_true(all(c("in", "out") %in% boxes$status))
    for(trial in 1:80){
      theta <- sample(seq(-2, 2 - 1 / 16, by = 1 / 16), 2)     # on edges of small boxes
      box <- which(boxes$lower_1 <= theta[1] & theta[1] < boxes$upper_1 &
                   boxes$lower_2 <= theta[2] & theta[2] < boxes$upper_2)
      p <- npc_shift_p(lines, theta, combn, rule)
      if(boxes$status[box] == "in")  expect_gt(p, 0.1)
      if(boxes$status[box] == "out") expect_lte(p, 0.1)
      expect_equal(npc_box_label(lines, theta, c(-2, -2), c(2, 2), 0.1, combn, 4, rule),
                   boxes$status[box])
    }
  }
})

test_that("with one outcome the textbook p-value does not dip where relabellings tie", {
  # Two relabellings below the observed line meet at shift 0. Under the
  # package rule that removes both from the count there, and the set
  # {p > 0.25} falls into two pieces.
  df <- data.frame(group = c("t", "t", "t", "c", "c", "c", "c", "c"),
                   y1 = c(24, 42, 18, 12, 48, 6, 6, 6))
  perm_set <- labellings(c("124", "356", "237", "348", "458", "238", "467", "125", "245", "126",
                           "235", "456", "358", "238", "147", "158", "126", "257", "248"), n = 8)
  lines <- shift_lines(df, "group", "y1", perm_set, treatment_value = "t")
  shifts <- c(-0.5, 0, 0.5)
  expect_equal(sapply(shifts, function(s) npc_shift_p(lines, s, rule = "package")),
               c(0.30, 0.25, 0.30))
  # one outcome, textbook rule: the omnibus p-value is the partial p-value
  textbook <- sapply(shifts, function(s) npc_shift_p(lines, s))
  expect_equal(textbook, sapply(shifts, function(s) npc_partial_p(lines, s)))
  expect_equal(textbook, c(0.25, 0.25, 0.25))
  # and it never decreases as the shift grows
  grid <- seq(-40, 40, by = 0.125)
  expect_false(is.unsorted(sapply(grid, function(s) npc_shift_p(lines, s))))
})

test_that("the textbook Tippett set is inside the Bonferroni rectangle", {
  df <- data.frame(group = rep(c(1, 2), each = 5),
                   y1 = c(68, 34, 87, 82, 59, 39, 1, 43, 14, 51),
                   y2 = c(85, 74, 7, 37, 92, 21, 54, 73, 79, 96))
  lines <- shift_lines(df, "group", c("y1", "y2"), all_labellings(10, 5))
  # Bonferroni rejects the origin at 0.05: a partial p-value is 6/253 <= 0.025
  expect_equal(min(npc_partial_p(lines, c(0, 0))), 6 / 253)
  expect_equal(npc_shift_p(lines, c(0, 0), rule = "package"), 13 / 253)   # accepted
  expect_lte(npc_shift_p(lines, c(0, 0)), 0.05)                           # rejected

  # p <= d * (smallest partial p) everywhere, so nothing below the Bonferroni
  # corner is in the set, and the band's outer corner is that corner
  band <- tippett_band(lines, 0.05)
  expect_equal(band$outer, shift_lower_bound(lines, 0.025))
  set.seed(49)
  for(trial in 1:300){
    theta <- round(runif(2, -60, 60))
    smallest <- min(npc_partial_p(lines, theta))
    p <- npc_shift_p(lines, theta)
    expect_true(smallest <= p && p <= 2 * smallest + 1e-12)
    if(any(theta < band$outer)) expect_lte(p, 0.05)
    if(all(theta >= band$inner)) expect_gt(p, 0.05)
  }
})

test_that("the two-stage textbook Tippett p-value is between m and d * m", {
  # m = smallest stage-one p-value; Tippett across items, any function across strata
  df <- make_data(52, integer = TRUE)
  perm_set <- relabel_set(df, "group", strata_col = "block", reps = 99, seed = 53)
  lines <- strata_lines(df, "group", outcomes, "block", perm_set)
  set.seed(54)
  for(trial in 1:60){
    theta <- round(runif(3, -3, 3) * 8) / 8
    smallest <- min(npc_partial_p(lines, theta, "tippett"))
    p <- npc_shift_p(lines, theta, "tippett")
    expect_true(smallest <= p && p <= 3 * smallest + 1e-12)
  }
})

test_that("a cache is not shared between rules or combining functions", {
  df <- make_data(50, integer = TRUE)
  perm_set <- relabel_set(df, "group", strata_col = "block", reps = 99, seed = 51)
  for(lines in list(shift_lines(df, "group", outcomes[1:2], perm_set),
                    strata_lines(df, "group", outcomes[1:2], "block", perm_set))){
    cache <- new.env()
    for(rule in c("textbook", "package", "textbook")) for(combn in c("tippett", "fisher")){
      expect_equal(npc_box_p(lines, c(-1, 0), c(0.5, 1), combn, cache, rule),
                   npc_box_p(lines, c(-1, 0), c(0.5, 1), combn, rule = rule))
    }
  }
  expect_error(npc_shift_p(lines, c(0, 0), rule = "other"))
})
