# Constant shift on d outcomes; group 1 is treated
make_hotelling_data <- function(seed, n1, n0, d, integer = FALSE){
  set.seed(seed)
  n <- n1 + n0
  df <- data.frame(group = sample(rep(1:2, c(n1, n0))))
  Y <- matrix(rnorm(n * d), n) %*% matrix(c(1, 0.8, 0.3, 0, 0.6, 0.5, 0, 0, 1)[seq_len(d * d)], d)
  Y <- Y + outer(df$group == 1, seq_len(d) / 2)
  if(integer) Y <- round(2 * Y)
  df[paste0("y", seq_len(d))] <- Y
  df
}

# Every labelling with as many ones as `group` has, except `group` itself
all_other_labellings <- function(group){
  n <- length(group)
  sets <- combn(n, sum(group == 1))
  lab <- matrix(2, ncol(sets), n)
  lab[cbind(rep(seq_len(ncol(sets)), each = nrow(sets)), as.vector(sets))] <- 1
  lab[!apply(lab, 1, function(r) all(r == group)), , drop = FALSE]
}

# Two-sample Hotelling T^2 from the textbook:
#   T^2 = (n1 n0 / n) (mean_1 - mean_0)' S^-1 (mean_1 - mean_0),
#   S = ((n1 - 1) S_1 + (n0 - 1) S_0) / (n - 2), the pooled covariance.
# A singular S (possible with integer data) gives T^2 = Inf.
t2_by_hand <- function(W, treated){
  a <- W[treated, , drop = FALSE]
  b <- W[!treated, , drop = FALSE]
  D <- colMeans(a) - colMeans(b)
  S <- ((nrow(a) - 1) * cov(a) + (nrow(b) - 1) * cov(b)) / (nrow(W) - 2)
  if(qr(S)$rank < ncol(W)) return(Inf)
  nrow(a) * nrow(b) / nrow(W) * sum(D * solve(S, D))
}
# The permutation p-value: remove the shift from the treated units, then
# recompute T^2 for the observed labelling and for every relabelling
p_by_hand <- function(df, cols, perm_set, shift, stat = t2_by_hand){
  W <- as.matrix(df[cols]) - outer(df$group == 1, shift)
  observed <- stat(W, df$group == 1)
  relabelled <- apply(perm_set == 1, 1, function(treated) stat(W, treated))
  (1 + sum(relabelled * (1 + 1e-9) >= observed * (1 - 1e-9))) / (nrow(perm_set) + 1)
}

hotelling_cases <- list(c(6, 6, 2), c(5, 8, 2), c(7, 7, 3), c(6, 9, 3))

test_that("hotelling_p equals the permutation Hotelling T^2 computed from its definition", {
  for(case in hotelling_cases) for(integer in c(FALSE, TRUE)){
    d <- case[3]
    cols <- paste0("y", seq_len(d))
    df <- make_hotelling_data(sum(case) + integer, case[1], case[2], d, integer)
    # random relabellings, plus the observed labelling and its mirror image
    perm_set <- rbind(relabel_set(df, "group", reps = 120, seed = 2), df$group, 3 - df$group)
    if(case[1] != case[2]) perm_set <- perm_set[-nrow(perm_set), ]
    lines <- hotelling_lines(df, "group", cols, perm_set, treatment_value = 1)
    set.seed(3)
    shifts <- rbind(lines$estimate + matrix(rnorm(8 * d, sd = 0.7), 8),
                    round(lines$estimate) + matrix(sample(-2:2, 6 * d, replace = TRUE), 6) / 2)
    for(i in seq_len(nrow(shifts)))
      expect_equal(hotelling_p(lines, shifts[i, ]), p_by_hand(df, cols, perm_set, shifts[i, ]))
    expect_equal(hotelling_p(lines, lines$estimate), 1)
    # the other group as treated: the same region, mirrored
    other <- hotelling_lines(df, "group", cols, perm_set, treatment_value = 2)
    expect_equal(hotelling_p(other, -shifts[1, ]), hotelling_p(lines, shifts[1, ]))
  }
})

test_that("every relabelling's set is convex and contains the estimate", {
  for(case in hotelling_cases){
    d <- case[3]
    df <- make_hotelling_data(1, case[1], case[2], d, integer = TRUE)
    lines <- hotelling_lines(df, "group", paste0("y", seq_len(d)),
                             relabel_set(df, "group", reps = 200, seed = 1), treatment_value = 1)
    smallest <- apply(lines$curve, 1, function(P)
      min(eigen(matrix(P, d), symmetric = TRUE, only.values = TRUE)$values))
    expect_true(all(smallest > -1e-10))
    expect_true(all(lines$const >= 0))
  }
})

test_that("the definition's p-value never rises along a ray, and the radius is where it crosses alpha", {
  for(case in hotelling_cases) for(integer in c(FALSE, TRUE)){
    d <- case[3]
    cols <- paste0("y", seq_len(d))
    df <- make_hotelling_data(10 + sum(case) + integer, case[1], case[2], d, integer)
    perm_set <- relabel_set(df, "group", reps = 99, seed = 4)
    lines <- hotelling_lines(df, "group", cols, perm_set, treatment_value = 1)
    set.seed(5)
    for(alpha in c(0.05, 0.2, 0.5)) for(i in 1:2){
      v <- rnorm(d)
      r <- hotelling_radius(lines, v, alpha)
      expect_true(is.finite(r) && r > 0)
      p_at <- function(t) p_by_hand(df, cols, perm_set, lines$estimate + t * v)
      expect_gt(p_at(r * (1 - 1e-6)), alpha)
      expect_lte(p_at(r * (1 + 1e-6)), alpha)
      along <- sapply(c(0, 0.1, 0.4, 0.8, 1, 1.3, 2, 5, 30) * r, p_at)
      expect_true(all(diff(along) <= 0))
    }
  }
  # alpha too small to reject anything: the region is everything
  expect_equal(hotelling_radius(lines, rep(1, d), alpha = 0.001), Inf)
})

test_that("the inner polygon is inside the region and the region inside the outer polygon", {
  in_polygon <- function(point, corners){            # union of the sectors' triangles
    side <- function(a, b) (b[1] - a[1]) * (point[2] - a[2]) - (b[2] - a[2]) * (point[1] - a[1])
    any(sapply(seq(1, nrow(corners), by = 3), function(s){
      sides <- c(side(corners[s, ], corners[s + 1, ]), side(corners[s + 1, ], corners[s + 2, ]),
                 side(corners[s + 2, ], corners[s, ]))
      all(sides >= 0) || all(sides <= 0)
    }))
  }
  for(integer in c(FALSE, TRUE)){
    df <- make_hotelling_data(20 + integer, 8, 10, 2, integer)
    cols <- c("y1", "y2")
    perm_set <- relabel_set(df, "group", reps = 199, seed = 6)
    lines <- hotelling_lines(df, "group", cols, perm_set, treatment_value = 1)
    alpha <- 0.1
    region <- hotelling_region_2d(lines, alpha, sectors = 60)
    expect_lte(region$area_inner, region$area_rays)
    expect_lte(region$area_rays, region$area_outer)
    expect_lt(region$gap, 0.05)
    # the exact boundary points are between the two polygons
    expect_equal(region$rays[1, ], lines$estimate + hotelling_radius(lines, lines$root[, 1], alpha) * lines$root[, 1])
    set.seed(7)
    reach <- max(abs(sweep(region$outer, 2, lines$estimate)))
    for(i in 1:300){
      point <- lines$estimate + runif(2, -1.1, 1.1) * reach
      p <- p_by_hand(df, cols, perm_set, point)
      if(in_polygon(point, region$inner)) expect_gt(p, alpha)
      if(p > alpha) expect_true(in_polygon(point, region$outer))
    }
    finer <- hotelling_region_2d(lines, alpha, sectors = 720)
    expect_lt(finer$gap, region$gap)
    volume <- hotelling_volume(lines, alpha, directions = 720)
    expect_equal(unname(volume[c("lower", "upper")]), c(finer$area_inner, finer$area_outer))
  }
})

test_that("the projection interval contains the extreme points found on many rays", {
  for(d in 2:3){
    df <- make_hotelling_data(30 + d, 9, 9, d)
    cols <- paste0("y", seq_len(d))
    perm_set <- relabel_set(df, "group", reps = 199, seed = 8)
    lines <- hotelling_lines(df, "group", cols, perm_set, treatment_value = 1)
    set.seed(9)
    V <- if(d == 2) cbind(cos(2 * pi * (1:720) / 720), sin(2 * pi * (1:720) / 720)) else
      matrix(rnorm(3000 * d), 3000)
    boundary <- sweep(hotelling_radius(lines, V, 0.1) * V, 2, lines$estimate, "+")
    # boundary points are in the region (ties count): check a few by hand
    for(i in 1:5) expect_gt(p_by_hand(df, cols, perm_set,
                                      lines$estimate + 0.999999 * (boundary[i, ] - lines$estimate)), 0.1)
    for(a in list(c(1, rep(0, d - 1)), rep(1, d), c(1, -1, rep(0, d - 2)))){
      seen <- range(boundary %*% a)
      interval <- hotelling_projection(lines, a, 0.1)
      expect_lte(interval[["lower_outer"]], seen[1])
      expect_gte(interval[["upper_outer"]], seen[2])
      expect_lte(interval[["lower_outer"]], interval[["lower_inner"]])
      expect_gte(interval[["upper_outer"]], interval[["upper_inner"]])
      # with the search the two ends close in on what the rays found
      tight <- hotelling_projection(lines, a, 0.1, tol = 0.02)
      expect_lte(tight[["lower_outer"]], seen[1])
      expect_gte(tight[["upper_outer"]], seen[2])
      middle <- sum(a * lines$estimate)
      expect_lte(tight[["upper_outer"]] - middle, 1.021 * (tight[["upper_inner"]] - middle))
      expect_lte(middle - tight[["lower_outer"]], 1.021 * (middle - tight[["lower_inner"]]))
    }
  }
})

test_that("the test has size at most alpha at the true shift: every assignment of a 4 v 4 design", {
  set.seed(11)
  control <- matrix(rnorm(16), 8)                    # Y(0): 8 units, 2 outcomes
  truth <- c(0.7, -0.3)
  first <- rep(1:2, each = 4)
  assignments <- rbind(first, all_other_labellings(first))      # all 70
  p <- apply(assignments, 1, function(group){
    df <- data.frame(group = group, y1 = control[, 1] + (group == 1) * truth[1],
                     y2 = control[, 2] + (group == 1) * truth[2])
    lines <- hotelling_lines(df, "group", c("y1", "y2"), all_other_labellings(group), treatment_value = 1)
    hotelling_p(lines, truth)
  })
  for(alpha in c(0.03, 0.05, 0.1, 0.2, 0.5)) expect_lte(mean(p <= alpha), alpha)
  # each labelling and its mirror image tie, so p is a multiple of 2/70
  expect_true(all(abs(p * 35 - round(p * 35)) < 1e-9))
})

test_that("a fixed weight gives the quadratic form of the difference in means", {
  quadratic <- function(A) function(W, treated){
    D <- colMeans(W[treated, , drop = FALSE]) - colMeans(W[!treated, , drop = FALSE])
    sum(D * (A %*% D))
  }
  for(integer in c(FALSE, TRUE)){
    df <- make_hotelling_data(40 + integer, 6, 8, 3, integer)
    cols <- paste0("y", 1:3)
    perm_set <- relabel_set(df, "group", reps = 99, seed = 12)
    A <- crossprod(matrix(c(2, 1, 0, 0, 1, 1, 1, 0, 3), 3))
    lines <- hotelling_lines(df, "group", cols, perm_set, treatment_value = 1, weight = A)
    set.seed(13)
    for(i in 1:6){
      shift <- lines$estimate + rnorm(3)
      expect_equal(hotelling_p(lines, shift), p_by_hand(df, cols, perm_set, shift, quadratic(A)))
    }
    r <- hotelling_radius(lines, c(1, 1, 0), 0.2)
    expect_gt(p_by_hand(df, cols, perm_set, lines$estimate + r * (1 - 1e-6) * c(1, 1, 0), quadratic(A)), 0.2)
    expect_lte(p_by_hand(df, cols, perm_set, lines$estimate + r * (1 + 1e-6) * c(1, 1, 0), quadratic(A)), 0.2)
  }
  # identity weight = the randomization F statistic of effect_f_lines() on
  # the stacked design (one row per unit and outcome)
  n <- nrow(df)
  stacked <- data.frame(group = rep(df$group, 3), y = unlist(df[cols]))
  f_lines <- effect_f_lines(stacked, "group", "y", kronecker(diag(3), rep(1, n)),
                            perm_set[, rep(seq_len(n), 3)], treatment_value = 1)
  identity <- hotelling_lines(df, "group", cols, perm_set, treatment_value = 1, weight = diag(3))
  for(i in 1:6){
    shift <- identity$estimate + rnorm(3)
    expect_equal(hotelling_p(identity, shift), effect_p(f_lines, shift))
  }
  V <- matrix(rnorm(12), 4)
  expect_equal(hotelling_radius(identity, V, 0.1), effect_radius(f_lines, V, 0.1))
})

test_that("one outcome: the region is the interval of the absolute difference in means", {
  df <- make_hotelling_data(50, 7, 6, 1, integer = TRUE)
  perm_set <- relabel_set(df, "group", reps = 99, seed = 14)
  lines <- hotelling_lines(df, "group", "y1", perm_set, treatment_value = 1)
  absolute <- function(W, treated) abs(mean(W[treated, ]) - mean(W[!treated, ]))
  for(shift in c(-1, 0, 0.5, 1, 2.25, 4))
    expect_equal(hotelling_p(lines, shift), p_by_hand(df, "y1", perm_set, shift, absolute))
  volume <- hotelling_volume(lines, 0.1)
  expect_equal(volume[["volume"]], sum(hotelling_radius(lines, rbind(1, -1), 0.1)))
})

test_that("volume in three dimensions comes with a Monte Carlo error", {
  df <- make_hotelling_data(60, 10, 10, 3)
  lines <- hotelling_lines(df, "group", paste0("y", 1:3), relabel_set(df, "group", reps = 199, seed = 15),
                           treatment_value = 1)
  set.seed(16)
  one <- hotelling_volume(lines, 0.1, directions = 1500)
  two <- hotelling_volume(lines, 0.1, directions = 1500)
  expect_gt(one[["error"]], 0)
  expect_lt(one[["error"]], 0.05 * one[["volume"]])
  expect_lt(abs(one[["volume"]] - two[["volume"]]), 5 * sqrt(one[["error"]]^2 + two[["error"]]^2))
})

test_that("hotelling_lines refuses designs it is not for", {
  df <- make_hotelling_data(70, 6, 6, 2)
  perm_set <- relabel_set(df, "group", reps = 19, seed = 1)
  df$block <- rep(1:2, 6)
  expect_error(hotelling_lines(df, "group", c("y1", "y2"), perm_set, 1, strata_col = "block"), "stratified")
  df$copy <- 2 * df$y1 - df$y2
  expect_error(hotelling_lines(df, "group", c("y1", "y2", "copy"), perm_set, 1), "singular")
  df$flat <- df$group                                # constant within both groups
  expect_error(hotelling_lines(df, "group", c("y1", "flat"), perm_set, 1), "singular")
  expect_error(hotelling_lines(df[1:3, ], "group", c("y1", "y2"), perm_set[, 1:3], 1))
  uneven <- perm_set
  uneven[1, ] <- c(rep(1, 7), rep(2, 5))
  expect_error(hotelling_lines(df, "group", c("y1", "y2"), uneven, 1), "as many units")
  expect_error(hotelling_lines(df, "group", c("y1", "y2"), perm_set, 1, weight = diag(c(1, -1))), "positive definite")
})

test_that("with d + 2 units every set is a slab and the p-value is still that of the definition", {
  df <- make_hotelling_data(80, 2, 3, 3, integer = TRUE)
  cols <- paste0("y", 1:3)
  perm_set <- all_other_labellings(df$group)
  lines <- hotelling_lines(df, "group", cols, perm_set, treatment_value = 1)
  expect_true(all(lines$size == Inf))
  expect_equal(unname(hotelling_projection(lines, c(1, 0, 0), 0.3)[c("lower_outer", "upper_outer")]), c(-Inf, Inf))
  # along a ray the sets are still intervals: the radius is where the count drops
  v <- c(1, -2, 0.5)
  r <- hotelling_radius(lines, v, 0.3)
  expect_gt(hotelling_p(lines, lines$estimate + 0.999 * r * v), 0.3)
  expect_lte(hotelling_p(lines, lines$estimate + 1.001 * r * v), 0.3)
})
