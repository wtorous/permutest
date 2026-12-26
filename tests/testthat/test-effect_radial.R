# Effect modification data: effect on unit i is sum(U[i, ] * eta)
make_radial_data <- function(seed, n = 24, p = 2, integer = FALSE, blocks = 1){
  set.seed(seed)
  df <- data.frame(block = rep(seq_len(blocks), length.out = n))
  df$group <- ave(seq_len(n), df$block, FUN = function(i) sample(rep(c(1, 2), length.out = length(i))))
  x <- matrix(rnorm(n * (p - 1)), n)
  if(integer) x <- round(2 * x)
  U <- cbind(1, scale(x, scale = FALSE))
  df$y <- rnorm(n) + 0.5 * df$block + (df$group == 1) * as.vector(U %*% rep(1, p))
  if(integer) df$y <- round(2 * df$y)
  list(df = df, U = U)
}

# The statistic from its definition, with n by n projections: the squared
# length of the projection of the residualised control outcomes on the
# residualised interaction columns of each labelling. Row 1 is the observed one.
f_by_hand <- function(df, U, perm_set, eta, adjust = U){
  residual <- function(v) stats::lm.fit(adjust, v)$residuals
  e <- residual(df$y - (df$group == 1) * as.vector(U %*% eta))
  apply(rbind(df$group, perm_set) == 1, 1, function(labelled){
    B <- qr(matrix(residual(labelled * U), nrow(U)))
    sum(qr.fitted(B, e)^2)
  })
}
p_f_by_hand <- function(...){
  Q <- f_by_hand(...)
  (1 + sum(Q[-1] * (1 + 1e-9) >= Q[1] * (1 - 1e-9))) / length(Q)
}

test_that("effect_p with effect_f_lines matches the definition", {
  for(p in 1:3) for(integer in c(FALSE, TRUE)){
    data <- make_radial_data(p + 10 * integer, p = p, integer = integer)
    perm_set <- relabel_set(data$df, "group", reps = 99, seed = 1)
    lines <- effect_f_lines(data$df, "group", "y", data$U, perm_set, treatment_value = 1)
    for(shift in list(0, 0.4, c(1, -2, 0.5))){
      eta <- rep(1, p) + rep_len(shift, p)
      expect_equal(effect_p(lines, eta), p_f_by_hand(data$df, data$U, perm_set, eta))
    }
    expect_equal(effect_p(lines, lines$estimate), 1)
  }
})

test_that("the estimate is the interaction coefficient of least squares", {
  data <- make_radial_data(3, p = 3)
  lines <- effect_f_lines(data$df, "group", "y", data$U,
                          relabel_set(data$df, "group", reps = 9, seed = 1), treatment_value = 1)
  treated <- (data$df$group == 1) + 0
  fit <- stats::lm.fit(cbind(data$U, treated * data$U), data$df$y)
  expect_equal(lines$estimate, unname(fit$coefficients[4:6]))
})

test_that("with one parameter it is the two-sided difference in means", {
  data <- make_radial_data(4, p = 1)
  perm_set <- relabel_set(data$df, "group", reps = 199, seed = 2)
  lines <- effect_f_lines(data$df, "group", "y", data$U, perm_set, treatment_value = 1)
  y0 <- data$df$y - 0.3 * (data$df$group == 1)
  gap <- function(labels) abs(mean(y0[labels == 1]) - mean(y0[labels == 2]))
  by_hand <- (1 + sum(apply(perm_set, 1, gap) >= gap(data$df$group) - 1e-12)) / 200
  expect_equal(effect_p(lines, 0.3), by_hand)
})

test_that("every relabelling's set is convex and holds the estimate", {
  data <- make_radial_data(5, n = 12, p = 3, integer = TRUE)
  perm_set <- relabel_set(data$df, "group", reps = 300, seed = 3)
  lines <- effect_f_lines(data$df, "group", "y", data$U, perm_set, treatment_value = 1)
  smallest <- apply(lines$curve, 1, function(P) min(eigen(matrix(P, 3), symmetric = TRUE)$values))
  expect_true(all(smallest > -1e-9))
  expect_true(all(lines$const >= 0))
})

test_that("effect_radius is where the p-value crosses alpha", {
  for(p in 2:3) for(integer in c(FALSE, TRUE)){
    data <- make_radial_data(20 + p + 10 * integer, p = p, integer = integer)
    perm_set <- relabel_set(data$df, "group", reps = 99, seed = 4)
    lines <- effect_f_lines(data$df, "group", "y", data$U, perm_set, treatment_value = 1)
    set.seed(5)
    directions <- matrix(rnorm(6 * p), 6)
    for(alpha in c(0.05, 0.2)){
      radius <- effect_radius(lines, directions, alpha)
      for(r in 1:6){
        at <- function(scale) p_f_by_hand(data$df, data$U, perm_set,
                                          lines$estimate + scale * radius[r] * directions[r, ])
        expect_gt(at(1 - 1e-4), alpha)
        expect_lte(at(1 + 1e-4), alpha)
      }
    }
  }
})

test_that("a labelling drawn again, or its mirror image, always counts", {
  data <- make_radial_data(6, n = 8, p = 2)
  labels <- data$df$group
  perm_set <- rbind(labels, 3 - labels, relabel_set(data$df, "group", reps = 17, seed = 1))
  lines <- effect_f_lines(data$df, "group", "y", data$U, perm_set, treatment_value = 1)
  expect_true(all(lines$same[1:2]))
  expect_equal(effect_radius(lines, c(1, 1), alpha = 0.1), Inf)       # k = 2, two sets are everything
  expect_gte(effect_p(lines, c(50, -50)), 3 / 20)
})

test_that("effect_region_2d polygons are inside and outside the region", {
  data <- make_radial_data(7, n = 30, p = 2)
  perm_set <- relabel_set(data$df, "group", reps = 199, seed = 6)
  lines <- effect_f_lines(data$df, "group", "y", data$U, perm_set, treatment_value = 1)
  region <- effect_region_2d(lines, alpha = 0.1, sectors = 24)
  expect_lte(region$area_inner, region$area_outer)
  p_at <- function(eta) p_f_by_hand(data$df, data$U, perm_set, eta)
  set.seed(8)
  for(s in sample(24, 12)){
    weights <- runif(3); weights <- weights / sum(weights)
    corner <- 3 * (s - 1) + 1:3
    expect_gt(p_at(colSums(weights * region$inner[corner, ])), 0.1)
    # just beyond the far edge of the outer triangle, still in the sector
    far <- colSums(c(0.5, 0.5) * weights[1:2] / sum(weights[1:2]) * 2 * region$outer[corner[2:3], ])
    beyond <- lines$estimate + 1.001 * (far - lines$estimate)
    expect_lte(p_at(beyond), 0.1)
  }
  finer <- effect_region_2d(lines, alpha = 0.1, sectors = 96)
  expect_lt(finer$gap, region$gap)
  expect_gte(finer$area_inner, region$area_inner - 1e-12)
})

test_that("effect_projection brackets the range found by many rays", {
  for(p in 2:3){
    data <- make_radial_data(30 + p, n = 30, p = p)
    perm_set <- relabel_set(data$df, "group", reps = 199, seed = 7)
    lines <- effect_f_lines(data$df, "group", "y", data$U, perm_set, treatment_value = 1)
    set.seed(9)
    directions <- matrix(rnorm(4000 * p), 4000)
    points <- effect_radius(lines, directions, 0.1) * directions      # boundary points
    for(a in list(c(1, rep(0, p - 1)), c(1, rep(-0.7, p - 1)))){
      by_rays <- range(points %*% a) + sum(a * lines$estimate)
      quick <- effect_projection(lines, a, 0.1)
      searched <- effect_projection(lines, a, 0.1, tol = 0.02)
      for(bounds in list(quick, searched)){
        expect_lte(bounds[["lower_outer"]], by_rays[1] + 1e-9)
        expect_gte(bounds[["upper_outer"]], by_rays[2] - 1e-9)
        expect_lte(bounds[["lower_outer"]], bounds[["lower_inner"]])
        expect_gte(bounds[["upper_outer"]], bounds[["upper_inner"]])
        # inner ends are attained: the p-value there is above alpha
        expect_gte(bounds[["upper_inner"]], sum(a * lines$estimate))
      }
      middle <- sum(a * lines$estimate)
      expect_lte(searched[["upper_outer"]] - middle, 1.02 * (searched[["upper_inner"]] - middle) + 1e-9)
      expect_lte(middle - searched[["lower_outer"]], 1.02 * (middle - searched[["lower_inner"]]) + 1e-9)
      expect_lte(searched[["upper_outer"]], quick[["upper_outer"]] + 1e-9)
      expect_gte(searched[["upper_inner"]], by_rays[2] - 0.02 * (by_rays[2] - middle))
    }
  }
})

test_that("effect_band is effect_projection row by row", {
  data <- make_radial_data(40, n = 30, p = 2)
  lines <- effect_f_lines(data$df, "group", "y", data$U,
                          relabel_set(data$df, "group", reps = 99, seed = 1), treatment_value = 1)
  band <- effect_band(lines, cbind(1, c(-1, 0, 1)), alpha = 0.1)
  expect_equal(unname(unlist(band[2, -1])), unname(as.vector(effect_projection(lines, c(1, 0), 0.1))))
  expect_true(all(band$lower_outer <= band$estimate & band$estimate <= band$upper_outer))
})

test_that("blocked designs: block indicators in `adjust`, labels shuffled within blocks", {
  data <- make_radial_data(50, n = 24, p = 2, blocks = 3)
  perm_set <- relabel_set(data$df, "group", strata_col = "block", reps = 99, seed = 2)
  adjust <- cbind(model.matrix(~ factor(block), data$df), data$U[, 2])
  lines <- effect_f_lines(data$df, "group", "y", data$U, perm_set, adjust = adjust, treatment_value = 1)
  for(eta in list(c(1, 1), c(0, 2))){
    expect_equal(effect_p(lines, eta), p_f_by_hand(data$df, data$U, perm_set, eta, adjust))
  }
  smallest <- apply(lines$curve, 1, function(P) min(eigen(matrix(P, 2), symmetric = TRUE)$values))
  expect_true(all(smallest > -1e-9))
  radius <- effect_radius(lines, c(1, 0.5), 0.1)
  at <- function(scale) p_f_by_hand(data$df, data$U, perm_set, lines$estimate + scale * radius * c(1, 0.5), adjust)
  expect_gt(at(1 - 1e-4), 0.1)
  expect_lte(at(1 + 1e-4), 0.1)
})
