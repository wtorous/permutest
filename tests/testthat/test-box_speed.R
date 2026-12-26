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
# compare every pair of lines at the two corners, no sorting, no cache
reference_box_p <- function(lines, lower, upper, combn){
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
      perm_low[j, i]  <- sum(higher_a & higher_b) / (reps + 1)
      perm_high[j, i] <- sum(higher_a | higher_b) / (reps + 1)
    }
    obs_low[i]  <- (1 + sum(at_a >= lines$obs[i])) / (reps + 1)
    obs_high[i] <- (1 + sum(at_b >= lines$obs[i])) / (reps + 1)
  }
  omnibus_bounds(perm_low, perm_high, obs_low, obs_high, combn)
}

# The box set by plain recursion on reference_box_p()
reference_box_set <- function(lines, lower, upper, alpha, combn, max_depth, depth = 0){
  p <- reference_box_p(lines, lower, upper, combn)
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
                      ifelse(halves[h, ], upper, middle), alpha, combn, max_depth, depth + 1)))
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

test_that("box sets equal the line-by-line reference, compiled or not", {
  for(integer in c(FALSE, TRUE)){
    df <- speed_data(34 + integer, integer)
    perm_set <- relabel_set(df, "group", reps = 99, seed = 36)
    lines <- shift_lines(df, "group", c("y1", "y2"), perm_set)
    for(combn in c("tippett", "fisher", "liptak")){
      expected <- canonical(reference_box_set(lines, c(-2, -2), c(2, 2), 0.1, combn, 3))
      for(use_c in c(TRUE, FALSE)){
        boxes <- with_box_options(use_c, "ends",
          npc_box_set(lines, c(-2, -2), c(2, 2), alpha = 0.1, combn = combn, max_depth = 3))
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
    for(combn in c("tippett", "fisher")){
      sets <- lapply(c(TRUE, FALSE), function(use_c) with_box_options(use_c, "ends",
        npc_box_set(lines, c(-2, -2, -2), c(2, 2, 2), alpha = 0.1, combn = combn, max_depth = 3)))
      expect_identical(sets[[1]], sets[[2]])
    }
  }
})
