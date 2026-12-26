# Confidence regions for effect models that are linear in their parameters,
# by inverting a randomization test over boxes of parameter values.
#
# Model. A treated unit's control outcome is imputed as
#
#     Y_i(0; eta) = Y_i - h_i' eta,        eta = (eta_1, ..., eta_p),
#
# where h_i is a known vector (row i of the "effect design" H); control units
# keep Y_i. Examples:
#     constant shift        h_i = 1
#     effect modification   h_i = (1, x_i - mean(x)),   effect = h_i' eta
#     location-scale        Y_i(1) = a + b Y_i(0): see location_scale_lines()
#
# Statistic. The imputed control outcomes are residualised on the scores
# (so the statistic is centred) and, for score k and relabelling j,
#
#     S_jk(eta) = sum over units labelled treated by j of g_ik * residual_i(eta).
#
# Residualising is linear, so S_j(eta) = start_j + slopes_j eta: a line in eta
# for every relabelling. The test statistic is Q_j = S_j' W S_j, a quadratic
# in eta. A relabelling counts against the observed labelling when
# Q_j >= Q_observed, i.e. when the quadratic D_j = Q_j - Q_observed is >= 0,
# and D_j can be bounded over a whole box of eta.
#
# Row 1 of every matrix below is the observed labelling; rows 2, 3, ... are
# the relabellings.


# A relabelling counts when its statistic is at least the observed one. The
# comparison is (1 + TIE) Q_j >= (1 - TIE) Q_observed, so that exact ties
# still count after rounding error (as rounding does in combine_rows()).
TIE <- 1e-9


#' Write every relabelling's statistics as lines in the effect parameters
#'
#' For the model in which treated unit i has control outcome
#' `Y_i - sum(H[i, ] * eta)`. With `H = cbind(1, x - mean(x))` this is effect
#' modification by x: the effect on unit i is `eta_1 + eta_2 (x_i - mean(x))`.
#'
#' The test is exact when `scores` and `W` are fixed before the labels are
#' seen: they may use covariates, but not the outcomes or the labels.
#'
#' @param df A data frame with no missing values in the columns used
#' @param group_col The name of the column in df that corresponds to the group label
#' @param outcome_col The name of the outcome column
#' @param H Effect design: a matrix with one row per row of df and one
#'   column per parameter. Row i may use unit i's covariates and outcome.
#' @param perm_set Matrix of relabellings, one per row (see [relabel_set()])
#' @param scores Matrix with one row per row of df and one column per
#'   statistic; default `H`. Include a column of ones.
#' @param W Weight matrix of the quadratic statistic S' W S; default
#'   `solve(crossprod(scores))`
#' @param treatment_value The group label that counts as treated; default is
#'   the first label in df, as in [permutation_test()]
#' @return A list. `start` (labellings by statistics) and `slopes` (one such
#'   matrix per parameter) give each labelling's statistics as
#'   `start + eta_1 * slopes[[1]] + ...`; row 1 is the observed labelling.
#'   Also `W`, `curve` (each labelling's matrix of second derivatives of its
#'   quadratic statistic, halved, one row per labelling) and `same` (labellings
#'   whose statistic equals the observed one at every eta).
#' @export
#' @examples
#' set.seed(1)
#' data <- data.frame(group = rep(1:2, each = 20), x = rnorm(40))
#' data$y <- rnorm(40) + (data$group == 1) * (1 + 0.5 * data$x)
#' H <- cbind(1, data$x - mean(data$x))
#' perm_set <- relabel_set(data, "group", reps = 199)
#' lines <- effect_lines(data, "group", "y", H, perm_set)
#' effect_p(lines, c(1, 0.5))
effect_lines <- function(df, group_col, outcome_col, H, perm_set,
                         scores = H, W = solve(crossprod(scores)),
                         treatment_value = unique(df[[group_col]])[1]){
  H <- as.matrix(H)
  scores <- as.matrix(scores)
  y <- df[[outcome_col]]
  stopifnot(!anyNA(y), !anyNA(H), ncol(perm_set) == nrow(df), nrow(H) == nrow(df))
  q <- ncol(scores)
  linear_lines(treated      = df[[group_col]] == treatment_value,
               perm_treated = perm_set == treatment_value,
               outcomes = matrix(y, length(y), q),
               designs  = rep(list(H), q),
               scores = scores, adjust = scores, W = W)
}


# The work behind effect_lines(). Statistic k uses column k of `outcomes`,
# the effect design `designs[[k]]` and column k of `scores`; everything is
# residualised on `adjust`.
linear_lines <- function(treated, perm_treated, outcomes, designs, scores, adjust, W){
  labelled <- rbind(treated, perm_treated) + 0       # row 1: observed labelling
  p <- ncol(designs[[1]])
  q <- ncol(scores)
  residual <- function(v) qr.resid(qr(adjust), v)

  start <- matrix(0, nrow(labelled), q)
  slopes <- rep(list(start), p)
  for(k in seq_len(q)){
    start[, k] <- labelled %*% (scores[, k] * residual(outcomes[, k]))
    # Only observed-treated units have their outcome changed by eta
    change <- -labelled %*% (scores[, k] * residual(treated * designs[[k]]))
    for(l in seq_len(p)) slopes[[l]][, k] <- change[, l]
  }

  # Q_j(eta) = ... + eta' A_j eta with A_j[l, m] = slopes_l' W slopes_m
  curve <- matrix(0, nrow(labelled), p^2)
  for(l in seq_len(p)) for(m in seq_len(p))
    curve[, (m - 1) * p + l] <- rowSums((slopes[[l]] %*% W) * slopes[[m]])

  # Labellings whose line is the observed line or minus it (the observed
  # labelling drawn again, or its mirror image): equal statistic everywhere
  all_lines <- cbind(start, do.call(cbind, slopes))
  first <- all_lines[rep(1, nrow(all_lines)), , drop = FALSE]
  tiny <- 1e-12 * max(abs(all_lines))
  same <- rowSums(abs(all_lines - first)) <= tiny | rowSums(abs(all_lines + first)) <= tiny

  list(start = start, slopes = slopes, W = W, curve = curve, same = same)
}


#' Lines for a location-scale effect, Y(1) = a + b Y(0)
#'
#' A treated unit's control outcome is `c Y - e` with `c = 1 / b` and
#' `e = a / b`. Two statistics are used: the treated sum of the imputed
#' control outcomes and the treated sum of their squares (both centred), so
#' that the test has power for the scale as well as for the location. The
#' statistics are lines in the five quantities `(1 - c, e, 1 - c^2, c e, e^2)`;
#' pass `lift = location_scale_lift` to [effect_p()], [effect_box_p()] and
#' [effect_box_set()] to work with `(c, e)` directly. A region for (c, e) is
#' read as a region for `a = e / c` and `b = 1 / c`.
#'
#' @param df,group_col,outcome_col,perm_set,treatment_value As in [effect_lines()]
#' @param W Weight matrix (2 by 2) of the quadratic statistic. The default is
#'   the inverse covariance of the two statistics over the relabellings at
#'   c = 1, e = 0 (no effect). It is computed from the observed outcomes, so
#'   with the default the test is approximate; a W fixed in advance keeps it
#'   exact.
#' @return As [effect_lines()], with five parameters
#' @export
#' @examples
#' set.seed(1)
#' data <- data.frame(group = rep(1:2, each = 30), y = rnorm(60))
#' data$y[data$group == 1] <- 1 + 1.5 * data$y[data$group == 1]
#' perm_set <- relabel_set(data, "group", reps = 199)
#' lines <- location_scale_lines(data, "group", "y", perm_set)
#' effect_p(lines, c(1 / 1.5, 1 / 1.5), lift = location_scale_lift)   # a = 1, b = 1.5
location_scale_lines <- function(df, group_col, outcome_col, perm_set, W = NULL,
                                 treatment_value = unique(df[[group_col]])[1]){
  y <- df[[outcome_col]]
  stopifnot(!anyNA(y), ncol(perm_set) == nrow(df))
  one <- rep(1, length(y))
  # c y - e      = y   - ( (1 - c) y           + e )
  # (c y - e)^2  = y^2 - ( (1 - c^2) y^2 + 2 c e y - e^2 )
  designs <- list(cbind(y, one, 0, 0, 0),
                  cbind(0, 0, y^2, 2 * y, -one))
  build <- function(W)
    linear_lines(treated      = df[[group_col]] == treatment_value,
                 perm_treated = perm_set == treatment_value,
                 outcomes = cbind(y, y^2), designs = designs,
                 scores = cbind(one, one), adjust = cbind(one), W = W)
  if(is.null(W)) W <- solve(stats::cov(build(diag(2))$start[-1, ]))
  build(W)
}


#' Where a box of (c, e) sits among the location-scale line parameters
#'
#' The line parameters `(1 - c, e, 1 - c^2, c e, e^2)` are a curved function
#' of (c, e). Over a box with middle m they equal their value at m, plus a
#' matrix times the offset from m, plus a remainder made of products of two
#' offsets, which is at most `slack` in size.
#'
#' @param lower,upper Corners of a box of `c(c, e)`
#' @return A list: `middle` (line parameters at the middle of the box),
#'   `jacobian` (their derivatives there, 5 by 2) and `slack` (largest size
#'   of each remainder over the box)
#' @export
location_scale_lift <- function(lower, upper){
  m <- (lower + upper) / 2
  half <- (upper - lower) / 2
  list(middle   = c(1 - m[1], m[2], 1 - m[1]^2, m[1] * m[2], m[2]^2),
       jacobian = rbind(c(-1, 0), c(0, 1), c(-2 * m[1], 0), c(m[2], m[1]), c(0, 2 * m[2])),
       slack    = c(0, 0, half[1]^2, half[1] * half[2], half[2]^2))
}


#' Randomization p-value at one value of the effect parameters
#'
#' The statistic is S' W S and the p-value is
#' (1 + number of relabellings whose statistic is at least the observed one)
#' / (1 + number of relabellings), the counting rule of [npc()].
#'
#' @param lines Output of [effect_lines()], [location_scale_lines()] or
#'   [effect_f_lines()] (the randomization F statistic)
#' @param eta One value per parameter
#' @param lift Optional function that places a box of `eta` among the
#'   parameters of `lines`, such as [location_scale_lift()]
#' @return The p-value
#' @export
effect_p <- function(lines, eta, lift = NULL){
  if(inherits(lines, "effect_f_lines")) return(effect_f_p(lines, eta))
  effect_box_p(lines, lower = eta, upper = eta, lift = lift)[["p_low"]]
}


#' Bounds on the effect-model p-value over a box of parameter values
#'
#' Each relabelling's comparison with the observed labelling is a quadratic
#' D(eta) = Q(eta) - Q_observed(eta). Around the middle m of the box,
#' D(eta) = D(m) + gradient' (eta - m) + (eta - m)' A (eta - m). Over the
#' box the middle term is bounded exactly and the last term entry by entry,
#' which gives a lowest and a highest possible value of D. A relabelling
#' certainly counts if the lowest is >= 0 and possibly counts if the highest is.
#'
#' @param lines Output of [effect_lines()] or [location_scale_lines()]
#' @param lower,upper Corners of the box, one value per parameter
#' @param lift As in [effect_p()]
#' @return `c(p_low, p_high)`: the p-value of [effect_p()] is between these
#'   for every parameter value in the box
#' @export
effect_box_p <- function(lines, lower, upper, lift = NULL){
  half <- (upper - lower) / 2
  # Line parameters over the box: middle + jacobian (eta - m) + remainder,
  # each remainder at most `slack` in size. Without a lift eta is the line
  # parameter itself.
  place <- if(is.null(lift))
    list(middle = (lower + upper) / 2, jacobian = diag(length(lower)), slack = 0)
  else lift(lower, upper)
  p <- length(place$middle)
  reps <- nrow(lines$start) - 1

  # Statistic at the middle, its Q and the gradient of Q, for every labelling
  S <- lines$start
  for(l in seq_len(p)) S <- S + place$middle[l] * lines$slopes[[l]]
  SW <- S %*% lines$W
  Q <- rowSums(SW * S)
  gradient <- sapply(lines$slopes, function(slope) 2 * rowSums(SW * slope))
  gradient <- matrix(gradient, ncol = p)

  # D = (1 + TIE) Q_j - (1 - TIE) Q_observed, term by term
  minus_observed <- function(x) (1 + TIE) * x[-1, , drop = FALSE] -
    (1 - TIE) * x[rep(1, reps), , drop = FALSE]
  D_middle <- minus_observed(cbind(Q))
  G <- minus_observed(gradient)
  linear <- abs(G %*% place$jacobian) %*% half + abs(G) %*% rep_len(place$slack, p)

  # Last term: each entry of A times a product of two offsets of the line
  # parameters. An offset is at most `reach`; a squared offset is between 0
  # and reach^2, a cross product between -reach * reach and +reach * reach.
  reach <- as.vector(abs(place$jacobian) %*% half) + place$slack
  A <- minus_observed(lines$curve)
  on_diagonal <- as.vector(diag(p)) == 1
  A_up <- abs(A)
  A_up[, on_diagonal] <- pmax(A[, on_diagonal], 0)
  A_down <- -abs(A)
  A_down[, on_diagonal] <- pmin(A[, on_diagonal], 0)
  products <- as.vector(outer(reach, reach))

  D_high <- D_middle + linear + A_up %*% products
  D_low  <- D_middle - linear + A_down %*% products

  same <- lines$same[-1]
  c(p_low  = (1 + sum(D_low >= 0 | same)) / (reps + 1),
    p_high = (1 + sum(D_high >= 0 | same)) / (reps + 1))
}


#' Confidence region for effect parameters, as a list of certified boxes
#'
#' The counterpart of [npc_box_set()] for [effect_lines()]: each box is "in"
#' (every parameter value in it has p-value above alpha), "out" (none has)
#' or, if the bounds of [effect_box_p()] cannot tell, cut in half along every
#' parameter and tried again. Boxes unresolved after `max_depth` cuts are
#' "undecided". The 1 - alpha confidence region contains every "in" box and
#' is contained in the "in" and "undecided" boxes together.
#'
#' @param lines Output of [effect_lines()] or [location_scale_lines()]
#' @param lower,upper Corners of the starting box, one value per parameter
#' @param alpha Significance level
#' @param max_depth Number of times a box may be halved
#' @param lift As in [effect_p()]
#' @return A data frame with one row per box: `lower_i` and `upper_i` for
#'   each parameter, `status`, `p_low`, `p_high` and `depth`
#' @export
#' @examples
#' set.seed(1)
#' data <- data.frame(group = rep(1:2, each = 20), x = rnorm(40))
#' data$y <- rnorm(40) + (data$group == 1) * (1 + 0.5 * data$x)
#' H <- cbind(1, data$x - mean(data$x))
#' perm_set <- relabel_set(data, "group", reps = 199)
#' lines <- effect_lines(data, "group", "y", H, perm_set)
#' boxes <- effect_box_set(lines, lower = c(-1, -2), upper = c(3, 2), max_depth = 4)
#' table(boxes$status)
effect_box_set <- function(lines, lower, upper, alpha = 0.05, max_depth = 6,
                           lift = NULL){
  d <- length(lower)
  to_do <- list(list(lower = lower, upper = upper, depth = 0))
  done <- list()
  status <- character(0)

  while(length(to_do) > 0){
    box <- to_do[[length(to_do)]]
    to_do[[length(to_do)]] <- NULL

    p <- effect_box_p(lines, box$lower, box$upper, lift)
    label <- if(p[["p_low"]] > alpha) "in" else
             if(p[["p_high"]] <= alpha) "out" else "undecided"

    if(label == "undecided" && box$depth < max_depth){
      middle <- (box$lower + box$upper) / 2
      for(corner in 0:(2^d - 1)){
        upper_half <- bitwAnd(corner, 2^(seq_len(d) - 1)) > 0
        to_do[[length(to_do) + 1]] <- list(
          lower = ifelse(upper_half, middle, box$lower),
          upper = ifelse(upper_half, box$upper, middle),
          depth = box$depth + 1)
      }
    } else {
      done[[length(done) + 1]] <- c(box$lower, box$upper, p, box$depth)
      status[length(done)] <- label
    }
  }

  boxes <- as.data.frame(do.call(rbind, done))
  names(boxes) <- c(paste0("lower_", seq_len(d)), paste0("upper_", seq_len(d)),
                    "p_low", "p_high", "depth")
  boxes$status <- status
  boxes[c(paste0("lower_", seq_len(d)), paste0("upper_", seq_len(d)),
          "status", "p_low", "p_high", "depth")]
}
