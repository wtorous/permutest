# Effect modification data: effect on unit i is eta_1 + eta_2 x1_i + eta_3 x2_i
# (x1, x2 centred). Integer data make ties between labellings common.
make_effect_data <- function(seed, n = 24, eta = c(1, 0.5, -0.5), integer = FALSE){
  set.seed(seed)
  df <- data.frame(group = sample(rep(c(1, 2), each = n / 2)),
                   x1 = rnorm(n), x2 = rnorm(n))
  if(integer) df[c("x1", "x2")] <- round(2 * df[c("x1", "x2")])
  H <- cbind(1, df$x1 - mean(df$x1), df$x2 - mean(df$x2))
  df$y <- 0.5 * df$x1 + rnorm(n) + (df$group == 1) * as.vector(H %*% eta)
  if(integer) df$y <- round(2 * df$y)
  list(df = df, H = H)
}

# Location-scale data: treated outcome = a + b * control outcome
make_scale_data <- function(seed, n = 60, a = 1, b = 1.5){
  set.seed(seed)
  df <- data.frame(group = rep(c(1, 2), each = n / 2), y = rnorm(n))
  df$y[df$group == 1] <- a + b * df$y[df$group == 1]
  df
}

# The p-value from the definition, one relabelling at a time.
# control_outcome: every unit's imputed control outcome at the tested value.
# values: one column per statistic (what is summed over the treated units).
p_by_hand <- function(values, scores, adjust, W, treated, perm_treated){
  residuals <- sapply(seq_len(ncol(values)), function(k)
    stats::lm.fit(adjust, values[, k])$residuals)
  statistic <- function(labelled){
    S <- colSums(labelled * scores * residuals)
    sum(S * (W %*% S))
  }
  perm <- apply(perm_treated, 1, statistic)
  (1 + sum(perm >= statistic(treated))) / (1 + length(perm))
}

which_box <- function(boxes, point){
  d <- length(point)
  inside <- rep(TRUE, nrow(boxes))
  for(i in seq_len(d))
    inside <- inside & boxes[[paste0("lower_", i)]] <= point[i] &
      point[i] < boxes[[paste0("upper_", i)]]
  which(inside)
}

# TRUE if the p-value at every point agrees with the label of its box
labels_hold <- function(boxes, points, p_value, alpha){
  all(sapply(points, function(point){
    status <- boxes$status[which_box(boxes, point)]
    value <- p_value(point)
    (status != "in" || value > alpha) && (status != "out" || value <= alpha)
  }))
}

# TRUE if the p-value at every point lies within the bounds
bounds_hold <- function(bounds, points, p_value){
  values <- sapply(points, p_value)
  all(bounds[["p_low"]] <= values & values <= bounds[["p_high"]])
}

test_that("effect_p matches the definition, for two and three parameters", {
  made <- make_effect_data(1)
  df <- made$df
  perm_set <- relabel_set(df, "group", reps = 99, seed = 2)
  for(p in 2:3){
    H <- made$H[, 1:p]
    W <- solve(crossprod(H))
    lines <- effect_lines(df, "group", "y", H, perm_set,
                          treatment_value = 1)
    for(eta in list(c(0, 0, 0), c(1, 0.5, -0.5), c(0.3, -1, 2))){
      eta <- eta[1:p]
      control_outcome <- df$y - (df$group == 1) * as.vector(H %*% eta)
      expected <- p_by_hand(matrix(control_outcome, nrow(df), p), H, H, W,
                            df$group == 1, perm_set == 1)
      expect_equal(effect_p(lines, eta), expected)
    }
  }
})

test_that("the observed statistic is zero at the least-squares estimate", {
  # as for the residualised statistic of the project notes: the region is
  # centred where the regression ellipse is
  made <- make_effect_data(31)
  df <- made$df
  perm_set <- relabel_set(df, "group", reps = 99, seed = 32)
  lines <- effect_lines(df, "group", "y", made$H, perm_set, treatment_value = 1)
  fit <- stats::lm.fit(cbind(made$H, (df$group == 1) * made$H), df$y)
  estimate <- fit$coefficients[4:6]
  observed <- lines$start[1, ] + sapply(lines$slopes, function(slope) slope[1, ]) %*% estimate
  expect_lt(max(abs(observed)), 1e-10)
  expect_equal(effect_p(lines, estimate), 1)
})

test_that("with one parameter effect_p is the two-sided test of a constant shift", {
  df <- make_effect_data(3)$df
  perm_set <- relabel_set(df, "group", reps = 99, seed = 4)
  lines <- effect_lines(df, "group", "y", H = cbind(rep(1, nrow(df))), perm_set,
                        treatment_value = 1)
  for(shift in c(0, 0.75, 2)){
    shifted <- df$y - shift * (df$group == 1)
    perm <- abs(apply(perm_set == 1, 1, function(t) mean(shifted[t]) - mean(shifted[!t])))
    observed <- abs(mean(shifted[df$group == 1]) - mean(shifted[df$group != 1]))
    expect_equal(effect_p(lines, shift), (1 + sum(perm >= observed - 1e-12)) / 100)
  }
})

test_that("location-scale p-value matches the definition", {
  df <- make_scale_data(5)
  perm_set <- relabel_set(df, "group", reps = 99, seed = 6)
  W <- matrix(c(2, 0.3, 0.3, 1), 2)
  lines <- location_scale_lines(df, "group", "y", perm_set, W = W, treatment_value = 1)
  one <- rep(1, nrow(df))
  for(ab in list(c(0, 1), c(1, 1.5), c(-0.5, 0.7), c(2, 3))){
    control_outcome <- ifelse(df$group == 1, (df$y - ab[1]) / ab[2], df$y)
    expected <- p_by_hand(cbind(control_outcome, control_outcome^2), cbind(one, one),
                          cbind(one), W, df$group == 1, perm_set == 1)
    expect_equal(effect_p(lines, c(1, ab[1]) / ab[2], lift = location_scale_lift), expected)
  }
})

test_that("the lift's middle, jacobian and slack hold every point of the box", {
  set.seed(7)
  for(trial in 1:200){
    lower <- runif(2, -3, 3)
    upper <- lower + runif(2, 0, 2)
    place <- location_scale_lift(lower, upper)
    ce <- runif(2, lower, upper)
    point <- location_scale_lift(ce, ce)$middle
    straight <- place$middle + as.vector(place$jacobian %*% (ce - (lower + upper) / 2))
    expect_true(all(abs(point - straight) <= place$slack + 1e-12))
  }
})

test_that("effect box bounds hold at every point tried", {
  for(integer in c(FALSE, TRUE)){
    made <- make_effect_data(8, integer = integer)
    perm_set <- relabel_set(made$df, "group", reps = 199, seed = 9)
    set.seed(10)
    for(p in 1:3){
      lines <- effect_lines(made$df, "group", "y", made$H[, 1:p, drop = FALSE], perm_set,
                          treatment_value = 1)
      for(trial in 1:40){
        lower <- round(runif(p, -2, 2) * 8) / 8
        upper <- lower + sample(c(0.03125, 0.125, 0.5, 2), p, replace = TRUE)
        bounds <- effect_box_p(lines, lower, upper)
        # corners and the middle are where ties on integer data sit
        points <- c(replicate(10, runif(p, lower, upper), simplify = FALSE),
                    list(lower, upper, (lower + upper) / 2))
        expect_true(bounds_hold(bounds, points, function(eta) effect_p(lines, eta)))
      }
    }
  }
})

test_that("location-scale box bounds hold at every point tried", {
  df <- make_scale_data(11)
  perm_set <- relabel_set(df, "group", reps = 199, seed = 12)
  lines <- location_scale_lines(df, "group", "y", perm_set, treatment_value = 1)
  set.seed(13)
  for(trial in 1:60){
    lower <- c(runif(1, -0.5, 2), runif(1, -1, 2))        # a box of (c, e)
    upper <- lower + sample(c(0.02, 0.1, 0.5), 2, replace = TRUE)
    bounds <- effect_box_p(lines, lower, upper, lift = location_scale_lift)
    points <- replicate(10, runif(2, lower, upper), simplify = FALSE)
    expect_true(bounds_hold(bounds, points, function(ce)
      effect_p(lines, ce, lift = location_scale_lift)))
  }
})

test_that("with every labelling listed, the observed one and its mirror always count", {
  made <- make_effect_data(14, n = 8)
  df <- made$df
  treated_sets <- combn(8, 4)
  perm_set <- t(apply(treated_sets, 2, function(units) ifelse(1:8 %in% units, 1, 2)))
  lines <- effect_lines(df, "group", "y", made$H[, 1:2], perm_set,
                          treatment_value = 1)
  expect_equal(sum(lines$same[-1]), 2)
  set.seed(15)
  for(trial in 1:50){
    lower <- runif(2, -3, 3)
    upper <- lower + runif(2, 0, 2)
    bounds <- effect_box_p(lines, lower, upper)
    expect_gte(bounds[["p_low"]], 3 / 71)
    value <- effect_p(lines, runif(2, lower, upper))
    expect_true(bounds[["p_low"]] <= value && value <= bounds[["p_high"]])
  }
})

test_that("effect_box_set labels no point wrongly and tiles the starting box", {
  made <- make_effect_data(16, n = 40)
  perm_set <- relabel_set(made$df, "group", reps = 199, seed = 17)
  lines <- effect_lines(made$df, "group", "y", made$H[, 1:2], perm_set,
                          treatment_value = 1)
  boxes <- effect_box_set(lines, lower = c(-2, -3), upper = c(4, 3), alpha = 0.1,
                          max_depth = 6)
  expect_equal(names(boxes), c("lower_1", "lower_2", "upper_1", "upper_2",
                               "status", "p_low", "p_high", "depth"))
  area <- (boxes$upper_1 - boxes$lower_1) * (boxes$upper_2 - boxes$lower_2)
  expect_equal(sum(area), 36)
  expect_true(all(c("in", "out") %in% boxes$status))

  set.seed(18)
  points <- replicate(400, c(runif(1, -2, 4), runif(1, -3, 3)), simplify = FALSE)
  expect_true(labels_hold(boxes, points, function(eta) effect_p(lines, eta), 0.1))
})

test_that("three-parameter box set labels no point wrongly", {
  made <- make_effect_data(19, n = 40)
  perm_set <- relabel_set(made$df, "group", reps = 99, seed = 20)
  lines <- effect_lines(made$df, "group", "y", made$H, perm_set,
                          treatment_value = 1)
  boxes <- effect_box_set(lines, lower = c(-2, -3, -3), upper = c(4, 3, 3),
                          alpha = 0.1, max_depth = 4)
  expect_true(all(c("in", "out") %in% boxes$status))
  set.seed(21)
  points <- replicate(300, c(runif(1, -2, 4), runif(2, -3, 3)), simplify = FALSE)
  expect_true(labels_hold(boxes, points, function(eta) effect_p(lines, eta), 0.1))
})

test_that("effect modification region is about the size of the F ellipse (printed)", {
  set.seed(22)
  n <- 100
  df <- data.frame(group = sample(rep(c(1, 2), each = n / 2)), x = rnorm(n))
  H <- cbind(1, df$x - mean(df$x))
  df$y <- 0.5 * df$x + rnorm(n) + (df$group == 1) * as.vector(H %*% c(1, 0.5))
  perm_set <- relabel_set(df, "group", reps = 999, seed = 23)
  lines <- effect_lines(df, "group", "y", H, perm_set,
                          treatment_value = 1)

  # Classical 95% region for eta from the regression of y on H and treated * H
  treated <- df$group == 1
  fit <- stats::lm(df$y ~ H + I(treated * H) - 1)
  estimate <- stats::coef(fit)[3:4]
  V <- stats::vcov(fit)[3:4, 3:4]
  radius2 <- 2 * stats::qf(0.95, 2, n - 4)
  ellipse_area <- pi * radius2 * sqrt(det(V))

  half_width <- 2.5 * sqrt(radius2 * diag(V))
  boxes <- effect_box_set(lines, estimate - half_width, estimate + half_width,
                          max_depth = 7)
  area <- (boxes$upper_1 - boxes$lower_1) * (boxes$upper_2 - boxes$lower_2)
  inner <- sum(area[boxes$status == "in"]) / ellipse_area
  outer <- sum(area[boxes$status != "out"]) / ellipse_area
  cat(sprintf("\n  box region / F ellipse area: inner %.3f, outer %.3f (%d boxes)\n",
              inner, outer, nrow(boxes)))
  expect_lt(inner, outer)
  expect_equal(boxes$status[which_box(boxes, c(1, 0.5))], "in")
  # the region does not touch the edge of the starting box
  edge <- boxes$lower_1 == min(boxes$lower_1) | boxes$upper_1 == max(boxes$upper_1) |
          boxes$lower_2 == min(boxes$lower_2) | boxes$upper_2 == max(boxes$upper_2)
  expect_true(all(boxes$status[edge] == "out"))
})

test_that("location-scale region holds the true (a, b)", {
  # For this dataset the region is bounded; with 30 units a side it often is
  # not (the statistic has little power against a very large scale b).
  df <- make_scale_data(24)                       # a = 1, b = 1.5
  truth <- c(1 / 1.5, 1 / 1.5)                    # as (c, e) = (1 / b, a / b)
  perm_set <- relabel_set(df, "group", reps = 499, seed = 25)
  lines <- location_scale_lines(df, "group", "y", perm_set, treatment_value = 1)
  boxes <- effect_box_set(lines, lower = c(0, -1), upper = c(2, 3),
                          max_depth = 6, lift = location_scale_lift)
  expect_true(boxes$status[which_box(boxes, truth)] %in% c("in", "undecided"))
  expect_gt(effect_p(lines, truth, lift = location_scale_lift), 0.05)
  expect_true("in" %in% boxes$status)
  edge <- boxes$lower_1 == min(boxes$lower_1) | boxes$upper_1 == max(boxes$upper_1) |
          boxes$lower_2 == min(boxes$lower_2) | boxes$upper_2 == max(boxes$upper_2)
  expect_true(all(boxes$status[edge] == "out"))

  set.seed(26)
  points <- replicate(300, c(runif(1, 0, 2), runif(1, -1, 3)), simplify = FALSE)
  expect_true(labels_hold(boxes, points, function(ce)
    effect_p(lines, ce, lift = location_scale_lift), 0.05))
})
