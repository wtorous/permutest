# Two-group data with d outcomes; group 1 is treated
make_ray_data <- function(seed, n1, n0, d, integer = FALSE){
  set.seed(seed)
  n <- n1 + n0
  df <- data.frame(group = sample(rep(1:2, c(n1, n0))))
  Y <- matrix(rnorm(n * d), n) + 0.6 * rnorm(n) + outer(df$group == 1, rep(0.8, d))
  if(integer) Y <- round(2 * Y)
  df[paste0("y", seq_len(d))] <- Y
  df
}
ray_lines <- function(df, reps, seed = 1){
  cols <- setdiff(names(df), "group")
  shift_lines(df, "group", cols, relabel_set(df, "group", reps = reps, seed = seed), treatment_value = 1)
}
direct_p <- function(lines, start, direction, combn, t)
  sapply(t, function(s) npc_shift_p(lines, start + s * direction, combn, rule = "textbook"))
is_binary_fraction <- function(t) abs(t * 64 - round(t * 64)) == 0

# Compare a profile with npc_shift_p(): random points, the middle of every
# piece, and (where they are machine numbers) the breaks themselves
expect_profile_right <- function(profile, lines, start, direction, combn, at_breaks){
  from <- if(is.finite(profile$window[1])) profile$window[1] else min(profile$breaks) - 2
  to   <- if(is.finite(profile$window[2])) profile$window[2] else max(profile$breaks) + 2
  t <- runif(40, from, to)
  expect_equal(ray_p(profile, t), direct_p(lines, start, direction, combn, t))
  edges <- c(from, profile$breaks, to)
  middle <- (edges[-1] + edges[-length(edges)]) / 2
  keep <- diff(edges) > 1e-7                       # a shorter piece has no safe midpoint
  expect_equal(profile$pieces[keep], direct_p(lines, start, direction, combn, middle[keep]))
  expect_equal(ray_p(profile, middle[keep]), profile$pieces[keep])
  exact <- if(at_breaks) is_binary_fraction(profile$breaks) else rep(FALSE, length(profile$breaks))
  if(any(exact)){
    expect_equal(profile$at[exact], direct_p(lines, start, direction, combn, profile$breaks[exact]))
    expect_equal(ray_p(profile, profile$breaks[exact]), profile$at[exact])
  }
  # at a meeting the p-value is never above the value just after it
  expect_true(all(profile$at <= profile$pieces[-1]))
  expect_true(all(diff(profile$breaks) > 0))
  sum(exact)
}

test_that("ray_profile equals npc_shift_p on the whole ray (compiled and R sweeps)", {
  set.seed(100)
  cases <- list(list(df = make_ray_data(1, 8, 8, 2), start = c(0.2, -0.1), direction = c(1, 0.5), exact = FALSE),
                list(df = make_ray_data(2, 6, 9, 3, integer = TRUE), start = c(0, 0, 0), direction = c(1, 1, 1), exact = TRUE),
                list(df = make_ray_data(3, 7, 7, 3, integer = TRUE), start = c(1, 0, 0.5), direction = c(0.5, 0, 2), exact = TRUE))
  checked_breaks <- 0
  for(case in cases){
    lines <- ray_lines(case$df, reps = 60)
    for(combn in c("tippett", "fisher", "liptak")){
      profile <- ray_profile(lines, case$start, case$direction, combn)
      checked_breaks <- checked_breaks +
        expect_profile_right(profile, lines, case$start, case$direction, combn, case$exact)
      expect_gt(length(profile$breaks), 10)
      expect_equal(profile$pieces[length(profile$pieces)],
                   direct_p(lines, case$start, case$direction, combn, 1e6))
      # the R sweep gives the same profile
      old <- options(permutest.use_c = FALSE)
      reference <- ray_profile(lines, case$start, case$direction, combn)
      options(old)
      expect_identical(reference, profile)
    }
  }
  expect_gt(checked_breaks, 50)
})

test_that("ray_profile on a window, with many labellings, and with a function as combn", {
  set.seed(101)
  df <- make_ray_data(4, 10, 12, 4, integer = TRUE)
  lines <- ray_lines(df, reps = 300)
  start <- c(0, 0.5, 0, -0.5)
  direction <- c(1, 1, 2, 0.5)
  for(combn in c("tippett", "fisher", "liptak")){
    profile <- ray_profile(lines, start, direction, combn, window = c(-0.25, 1.5))
    expect_profile_right(profile, lines, start, direction, combn, TRUE)
    expect_equal(profile$p_from, npc_shift_p(lines, start - 0.25 * direction, combn))
    expect_equal(ray_p(profile, c(-0.25, -1, 2)), c(profile$p_from, NA, NA))
    # two windows joined give the values of one
    left <- ray_profile(lines, start, direction, combn, window = c(-0.25, 0.5))
    right <- ray_profile(lines, start, direction, combn, window = c(0.5, 1.5))
    t <- c(-0.2, 0.1, 0.3, 0.45, 0.5, 0.7, 1.1, 1.5)
    expect_equal(c(ray_p(left, t[1:4]), ray_p(right, t[5:8])), ray_p(profile, t))
  }
  product <- function(p) -prod(p)
  small <- ray_lines(make_ray_data(5, 6, 6, 2, integer = TRUE), reps = 40)
  profile <- ray_profile(small, c(0, 0), c(1, 1), product)
  expect_profile_right(profile, small, c(0, 0), c(1, 1), product, TRUE)
  expect_error(ray_profile(lines, start, direction, max_meetings = 100), "narrower")
})

test_that("ray_lower_bound is the first accepted point of a brute-force scan", {
  # every meeting time of two lines, by brute force, and the points half way between
  scan_points <- function(lines, start, direction){
    k <- c(0, lines$moved)
    times <- unlist(lapply(which(direction > 0), function(i){
      x <- c(lines$obs[i], lines$sums[, i])
      shift <- outer(x, x, "-") / -outer(k, k, "-")
      (shift[is.finite(shift)] - start[i]) / direction[i]
    }))
    times <- sort(unique(times))
    times <- times[c(TRUE, diff(times) > 1e-9)]
    edges <- c(times[1] - 1, times, times[length(times)] + 1)
    list(times = times, between = (edges[-1] + edges[-length(edges)]) / 2, before = times[1] - 1)
  }
  cases <- list(list(df = make_ray_data(6, 6, 6, 2, integer = TRUE), start = c(0, 0), direction = c(1, 1)),
                list(df = make_ray_data(7, 5, 8, 3, integer = TRUE), start = c(-1, 0, 0), direction = c(1, 2, 1)),
                list(df = make_ray_data(8, 7, 6, 2), start = c(0.1, 0), direction = c(1, 0.7)))
  for(case in cases){
    lines <- ray_lines(case$df, reps = 40, seed = 3)
    points <- scan_points(lines, case$start, case$direction)
    for(combn in c("tippett", "fisher", "liptak")){
      p_between <- direct_p(lines, case$start, case$direction, combn, points$between)
      p_at <- direct_p(lines, case$start, case$direction, combn, points$times)
      p_before <- direct_p(lines, case$start, case$direction, combn, points$before)
      for(alpha in c(0.05, 0.1, 0.3)){
        found <- ray_lower_bound(lines, case$start, case$direction, alpha, combn)
        if(p_before > alpha){ expect_equal(found$bound, -Inf); next }
        # first accepted open piece: piece i + 1 lies just after meeting time i
        piece <- match(TRUE, p_between[-1] > alpha)
        expect_equal(found$bound, points$times[piece], tolerance = 1e-9)
        expect_equal(found$p, p_between[piece + 1])
        # nothing before it is accepted, meeting times included
        expect_true(all(p_at[seq_len(piece - 1)] <= alpha))
        if(is_binary_fraction(points$times[piece])) expect_equal(found$attained, p_at[piece] > alpha)
        # sweeping in many short windows gives the same answer
        expect_equal(ray_lower_bound(lines, case$start, case$direction, alpha, combn, max_meetings = 150)$bound,
                     found$bound)
      }
    }
    # a function as combn is swept from the far end
    product <- function(p) -prod(p)
    p_between <- direct_p(lines, case$start, case$direction, product, points$between)
    found <- ray_lower_bound(lines, case$start, case$direction, 0.1, product)
    expect_equal(found$bound, points$times[match(TRUE, p_between[-1] > 0.1)], tolerance = 1e-9)
  }
})

test_that("with one outcome ray_lower_bound is shift_lower_bound", {
  for(integer in c(FALSE, TRUE)){
    lines <- ray_lines(make_ray_data(9 + integer, 9, 8, 1, integer), reps = 199)
    for(alpha in c(0.05, 0.2)) for(combn in c("tippett", "fisher", "liptak")){
      found <- ray_lower_bound(lines, 0, 1, alpha, combn)
      expect_equal(found$bound, shift_lower_bound(lines, alpha))
      expect_true(found$attained)
      expect_equal(ray_lower_bound(lines, 0.25, 2, alpha, combn)$bound, (shift_lower_bound(lines, alpha) - 0.25) / 2)
    }
  }
  # never rejected, and never accepted
  expect_equal(ray_lower_bound(lines, 0, 1, alpha = 0.001)$bound, -Inf)
  two <- ray_lines(make_ray_data(11, 8, 8, 2, integer = TRUE), reps = 99)
  low <- shift_lower_bound(two, 0.05 / 2)
  expect_equal(ray_lower_bound(two, c(0, low[2] - 1), c(1, 0), 0.05)$bound, Inf)
})

test_that("add_sum_line gives the sum statistic and Tippett plus sum", {
  df <- make_ray_data(12, 8, 9, 3, integer = TRUE)
  perm_set <- relabel_set(df, "group", reps = 150, seed = 2)
  cols <- c("y1", "y2", "y3")
  lines <- shift_lines(df, "group", cols, perm_set, treatment_value = 1)
  weights <- c(1, 2, 1)
  df$total <- as.vector(as.matrix(df[cols]) %*% weights)
  by_hand <- shift_lines(df, "group", c(cols, "total"), perm_set, treatment_value = 1)
  expect_equal(add_sum_line(lines, weights), by_hand, ignore_attr = TRUE)
  alone <- add_sum_line(lines, weights, only = TRUE)
  expect_equal(alone, shift_lines(df, "group", "total", perm_set, treatment_value = 1), ignore_attr = TRUE)
  shift <- c(0.5, 0, 1)
  expect_equal(npc_shift_p(add_sum_line(lines, weights), c(shift, sum(weights * shift))),
               npc_shift_p(by_hand, c(shift, sum(weights * shift))))

  # Tippett plus sum along a ray
  start <- c(0, 0, 0)
  direction <- c(1, 1, 1)
  plus <- add_sum_line(lines, weights)
  profile <- ray_profile(plus, c(start, sum(weights * start)), c(direction, sum(weights * direction)),
                         window = c(-1, 2))
  set.seed(102)
  expect_profile_right(profile, plus, c(start, 0), c(direction, 4), "tippett", TRUE)
  # the sum alone: a one-outcome test of sum(weights * shift)
  expect_equal(ray_lower_bound(alone, 0, sum(weights * direction), 0.05)$bound,
               shift_lower_bound(alone, 0.05) / 4)
  df$block <- rep(1:2, length.out = nrow(df))
  blocked <- strata_lines(df, "group", cols, "block", relabel_set(df, "group", "block", reps = 19, seed = 1),
                          treatment_value = 1)
  expect_error(add_sum_line(blocked), "strata")
  expect_error(ray_profile(blocked, c(0, 0, 0), c(1, 1, 1)), "strata")
})

test_that("rays refuse what they are not for", {
  lines <- ray_lines(make_ray_data(13, 6, 6, 2), reps = 19)
  expect_error(ray_profile(lines, c(0, 0), c(1, -1)), "direction")
  expect_error(ray_profile(lines, c(0, 0), c(0, 0)), "direction")
  expect_error(ray_lower_bound(lines, c(0, 0), c(-1, 0)), "direction")
  expect_error(ray_profile(lines, c(0, 0), c(1, 1), rule = "package"), "textbook")
  expect_error(ray_profile(lines, 0, 1))
})
