# The faster box code must not change a label. It is checked against the
# bounds computed straight from their definition, line by line, and against
# exact p-values at sampled shifts.

speed_data <- function(seed, integer = FALSE, n = 20){
  set.seed(seed)
  df <- data.frame(group = rep(c(1, 2), each = n / 2),
                   block = rep(c("a", "b"), times = n / 2),
                   y1 = rnorm(n), y2 = rnorm(n), y3 = rnorm(n))
  df$y1 <- df$y1 + (df$group == 1)
  if(integer) df[c("y1", "y2", "y3")] <- round(3 + df[c("y1", "y2", "y3")])
  df
}

# Run code with the package's options set, then put them back
with_box_options <- function(use_c, rank_bounds, code){
  old <- options(permutest.use_c = use_c, permutest.rank_bounds = rank_bounds)
  on.exit(options(old))
  code
}

# "ends" bounds on the omnibus p-value over a box, from the definition:
# compare every pair of lines at the two corners, no sorting, no cache.
# Under the textbook rule the observed line also counts for a relabelling.
reference_box_p <- function(lines, lower, upper, combn, rule){
  reps <- length(lines$moved)
  d <- length(lower)
  perm_low <- perm_high <- matrix(0, reps, d)
  obs_low <- obs_high <- matrix(0, 1, d)
  for(i in seq_len(d)){
    at_a <- lines$sums[, i] + lower[i] * lines$moved
    at_b <- lines$sums[, i] + upper[i] * lines$moved
    for(j in seq_len(reps)){
      higher_a <- lines$sums[, i] >= lines$sums[j, i] + lower[i] * (lines$moved[j] - lines$moved)
      higher_b <- lines$sums[, i] >= lines$sums[j, i] + upper[i] * (lines$moved[j] - lines$moved)
      obs_a <- rule == "textbook" && lines$obs[i] >= lines$sums[j, i] + lower[i] * lines$moved[j]
      obs_b <- rule == "textbook" && lines$obs[i] >= lines$sums[j, i] + upper[i] * lines$moved[j]
      perm_low[j, i]  <- (sum(higher_a & higher_b) + (obs_a && obs_b)) / (reps + 1)
      perm_high[j, i] <- (sum(higher_a | higher_b) + (obs_a || obs_b)) / (reps + 1)
    }
    obs_low[i]  <- (1 + sum(at_a >= lines$obs[i])) / (reps + 1)
    obs_high[i] <- (1 + sum(at_b >= lines$obs[i])) / (reps + 1)
  }
  omnibus_bounds(perm_low, perm_high, obs_low, obs_high, combn)
}

# The box set by plain recursion on reference_box_p()
reference_box_set <- function(lines, lower, upper, alpha, combn, max_depth, rule, depth = 0){
  p <- reference_box_p(lines, lower, upper, combn, rule)
  status <- if(p[["p_low"]] > alpha) "in" else if(p[["p_high"]] <= alpha) "out" else "undecided"
  if(status != "undecided" || depth == max_depth){
    return(data.frame(t(c(lower = lower, upper = upper)), status = status,
                      p_low = p[["p_low"]], p_high = p[["p_high"]], depth = depth))
  }
  d <- length(lower)
  middle <- (lower + upper) / 2
  halves <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), d)))
  do.call(rbind, lapply(seq_len(nrow(halves)), function(h)
    reference_box_set(lines, ifelse(halves[h, ], middle, lower),
                      ifelse(halves[h, ], upper, middle), alpha, combn, max_depth, rule, depth + 1)))
}

# Rows in a fixed order, as a plain matrix plus the labels
canonical <- function(boxes){
  d <- (ncol(boxes) - 4) / 2
  boxes <- boxes[do.call(order, unname(as.list(boxes[seq_len(2 * d)]))), ]
  list(numbers = unname(as.matrix(boxes[names(boxes) != "status"])), status = boxes$status)
}

# Which box of a set holds a shift
box_holding <- function(boxes, theta){
  d <- length(theta)
  inside <- rep(TRUE, nrow(boxes))
  for(i in seq_len(d)){
    inside <- inside & boxes[[paste0("lower_", i)]] <= theta[i] & theta[i] < boxes[[paste0("upper_", i)]]
  }
  which(inside)
}

test_that("slope_groups keeps every line, sorted within each slope", {
  set.seed(31)
  x <- round(4 * rnorm(60)); k <- sample(0:5, 60, replace = TRUE)
  groups <- slope_groups(x, k)
  expect_equal(sort(groups$x), sort(x))
  for(g in seq_along(groups$slope)){
    members <- groups$x[(groups$start[g] + 1):groups$start[g + 1]]
    expect_equal(members, sort(x[k == groups$slope[g]]))
  }
})

test_that("compiled and R counts agree, and match counting line by line", {
  set.seed(32)
  for(integer in c(FALSE, TRUE)){
    x <- if(integer) round(4 * rnorm(80)) else rnorm(80)
    k <- sample(0:6, 80, replace = TRUE)
    groups <- slope_groups(x, k)
    for(interval in list(c(-0.5, 0.75), c(0.25, 0.25), c(-2, 3))){
      a <- interval[1]; b <- interval[2]
      by_hand <- sapply(seq_along(x), function(j)
        sum(x + a * k >= x[j] + a * k[j] & x + b * k >= x[j] + b * k[j]))
      compiled <- with_box_options(TRUE, "ends", count_at_least(groups, x, k, a, b))
      plain    <- with_box_options(FALSE, "ends", count_at_least(groups, x, k, a, b))
      expect_identical(compiled, plain)
      expect_equal(compiled, by_hand)
    }
  }
})

test_that("rank_range is the smallest and largest rank over the interval", {
  set.seed(33)
  for(integer in c(FALSE, TRUE)){
    x <- if(integer) round(4 * rnorm(60)) else rnorm(60)
    k <- sample(0:5, 60, replace = TRUE)
    groups <- slope_groups(x, k)
    for(interval in list(c(-0.5, 0.75), c(0, 2), c(-3, -2.5))){
      a <- interval[1]; b <- interval[2]
      by_hand <- t(sapply(seq_along(x), function(j){
        # the rank can only change where line j meets another line, so try
        # the ends, every meeting point, and a point between neighbours
        meet <- (x[j] - x[k != k[j]]) / (k[k != k[j]] - k[j])
        meet <- sort(unique(c(a, b, meet[meet > a & meet < b])))
        thetas <- c(meet, (meet[-1] + meet[-length(meet)]) / 2)
        ranks <- sapply(thetas, function(theta) sum(x >= x[j] + theta * (k[j] - k)))
        range(ranks)
      }))
      # without a rounding allowance the range is exact
      compiled <- with_box_options(TRUE, "range", rank_range(groups, x, k, a, b, 0))
      plain    <- with_box_options(FALSE, "range", rank_range(groups, x, k, a, b, 0))
      expect_identical(compiled, plain)
      expect_equal(compiled, by_hand, ignore_attr = TRUE)

      # with one it can only widen
      compiled <- with_box_options(TRUE, "range", rank_range(groups, x, k, a, b, 1e-9))
      plain    <- with_box_options(FALSE, "range", rank_range(groups, x, k, a, b, 1e-9))
      expect_identical(compiled, plain)
      expect_true(all(compiled[, 1] <= by_hand[, 1] & by_hand[, 2] <= compiled[, 2]))

      # never looser than the counts at the two ends
      both   <- count_at_least(groups, x, k, a, b)
      either <- count_at_least(groups, x, k, a) + count_at_least(groups, x, k, b) - both
      expect_true(all(both <= compiled[, 1] & compiled[, 2] <= either))
    }
  }
})

test_that("box sets equal the line-by-line reference, compiled or not", {
  for(integer in c(FALSE, TRUE)){
    df <- speed_data(34 + integer, integer)
    perm_set <- relabel_set(df, "group", reps = 99, seed = 36)
    lines <- shift_lines(df, "group", c("y1", "y2"), perm_set)
    for(rule in c("textbook", "package")) for(combn in c("tippett", "fisher", "liptak")){
      expected <- canonical(reference_box_set(lines, c(-2, -2), c(2, 2), 0.1, combn, 3, rule))
      for(use_c in c(TRUE, FALSE)){
        boxes <- with_box_options(use_c, "ends",
          npc_box_set(lines, c(-2, -2), c(2, 2), alpha = 0.1, combn = combn, max_depth = 3, rule = rule))
        expect_identical(canonical(boxes), expected)
      }
    }
  }
})

test_that("three-outcome and stratified box sets do not depend on the compiled code", {
  df <- speed_data(37, integer = TRUE)
  perm_set <- relabel_set(df, "group", strata_col = "block", reps = 99, seed = 38)
  for(lines in list(shift_lines(df, "group", c("y1", "y2", "y3"), perm_set),
                    strata_lines(df, "group", c("y1", "y2", "y3"), "block", perm_set))){
    for(rank_bounds in c("ends", "range")){
      for(rule in c("textbook", "package")) for(combn in c("tippett", "fisher")){
        sets <- lapply(c(TRUE, FALSE), function(use_c) with_box_options(use_c, rank_bounds,
          npc_box_set(lines, c(-2, -2, -2), c(2, 2, 2), alpha = 0.1, combn = combn, max_depth = 3, rule = rule)))
        expect_identical(sets[[1]], sets[[2]])
      }
    }
  }
})

test_that("rank-range box sets label no shift wrongly and decide all that the end counts decide", {
  for(integer in c(FALSE, TRUE)){
    df <- speed_data(39 + integer, integer)
    perm_set <- relabel_set(df, "group", strata_col = "block", reps = 99, seed = 41)
    for(lines in list(shift_lines(df, "group", c("y1", "y2"), perm_set),
                      strata_lines(df, "group", c("y1", "y2"), "block", perm_set))){
      for(rule in c("textbook", "package")) for(combn in c("tippett", "fisher", "liptak")){
        ends <- with_box_options(TRUE, "ends",
          npc_box_set(lines, c(-2, -2), c(2, 2), alpha = 0.1, combn = combn, max_depth = 4, rule = rule))
        range <- with_box_options(TRUE, "range",
          npc_box_set(lines, c(-2, -2), c(2, 2), alpha = 0.1, combn = combn, max_depth = 4, rule = rule))
        expect_lte(nrow(range), nrow(ends))

        # every box decided by the end counts lies in range boxes with the same label
        kept <- sapply(which(ends$status != "undecided"), function(row){
          overlaps <- range$lower_1 < ends$upper_1[row] & ends$lower_1[row] < range$upper_1 &
                      range$lower_2 < ends$upper_2[row] & ends$lower_2[row] < range$upper_2
          all(range$status[overlaps] == ends$status[row])
        })
        expect_true(all(kept))

        # and no decided box is contradicted by the exact p-value
        set.seed(42)
        for(point in 1:60){
          theta <- if(point %% 2 == 0) runif(2, -2, 2) else round(runif(2, -2, 2) * 16) / 16
          theta <- pmin(theta, 2 - 1e-9)
          status <- range$status[box_holding(range, theta)]
          p <- npc_shift_p(lines, theta, combn, rule)
          expect_true(status == "undecided" || (status == "in") == (p > 0.1))
        }
      }
    }
  }
})

test_that("rank-range box bounds hold at sampled shifts and sit inside the end-count bounds", {
  for(integer in c(FALSE, TRUE)){
    df <- speed_data(43 + integer, integer)
    perm_set <- relabel_set(df, "group", reps = 99, seed = 45)
    lines <- shift_lines(df, "group", c("y1", "y2", "y3"), perm_set)
    set.seed(46)
    for(rule in c("textbook", "package")) for(combn in c("tippett", "fisher", "liptak")){
      for(trial in 1:10){
        lower <- round(runif(3, -2, 1) * 8) / 8
        upper <- lower + sample(c(0.125, 0.5, 1), 3, replace = TRUE)
        ends  <- with_box_options(TRUE, "ends", npc_box_p(lines, lower, upper, combn, rule = rule))
        range <- with_box_options(TRUE, "range", npc_box_p(lines, lower, upper, combn, rule = rule))
        expect_true(ends[["p_low"]] <= range[["p_low"]] && range[["p_high"]] <= ends[["p_high"]])
        for(point in 1:10){
          # half the points on the grid of eighths, where integer data tie
          theta <- if(point %% 2 == 0) runif(3, lower, upper) else
                   lower + (upper - lower) * sample(0:8, 3, replace = TRUE) / 8
          p <- npc_shift_p(lines, theta, combn, rule)
          expect_true(range[["p_low"]] <= p && p <= range[["p_high"]])
        }
      }
    }
  }
})
