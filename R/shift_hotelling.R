# Exact confidence region for a constant shift on several outcomes, from a
# quadratic (Hotelling-type) statistic. No boxes.
#
# Model. Y_i(1) = Y_i(0) + theta, one entry of theta per outcome. At a
# hypothesised theta the control table is known: W(theta) = Y - z theta',
# z the 0/1 observed labelling.
#
# Statistic. Hotelling's two-sample T^2 of the table W(theta), computed for
# the observed labelling and for every relabelling j, each with the pooled
# within-group covariance of its own two groups. Two-sided by nature.
# Counting rule: p = (1 + #{j : T2_j >= T2_observed}) / (N + 1); with one
# statistic this is the rule that ranks all N + 1 labellings together.
#
# Why it is cheap. Write
#     theta = estimate + root w,   estimate = difference in means,
#     root root' = E = within-group sums of squares and products (observed).
# Relabelling j counts at w exactly when
#     q_j(w) = const_j - 2 linear_j' w - w' curve_j w >= 0,
#     const_j  = |h_j|^2,   linear_j = c_j h_j,
#     curve_j  = a_j I + kappa h_j h_j',   a_j = 1 - c_j^2 - kappa |h_j|^2 >= 0,
# where kappa = n1 n0 / n, c_j = 1 - (units moved by j) / kappa, and
# h_j = root^-1 (difference in means, under j, of the table with the
# estimate removed). The fourth-order terms of T2_j - T2_observed cancel.
# So {q_j >= 0} is convex (an ellipsoid when a_j > 0) and contains the
# estimate: the region {p > alpha} = {points in at least
# k = floor(alpha (N + 1)) of the N sets} is star-shaped about the estimate
# and its radius in any direction is the k-th largest of N roots.
#
# With `weight` = a fixed positive definite matrix A the statistic is
# D_j' A D_j (D_j = difference in means under j). Then root' A root = I and
# curve_j = (1 - c_j^2) I: the sets are balls in the metric of A.
#
# The coefficients have the layout of effect_f_lines(), so the ray, polygon
# and projection code of effect_radial.R is used unchanged.


#' Quadratic coefficients of the permutation Hotelling test of a constant shift
#'
#' For a two-group experiment with several outcomes and the model in which
#' treatment adds the same vector `theta` to every unit's outcomes. At each
#' `theta` the test is the permutation version of Hotelling's two-sample
#' T^2 on the outcomes with `theta` removed from the treated units. Each
#' relabelling's comparison with the observed labelling is a quadratic in
#' `theta`; this function returns its coefficients, from which
#' [hotelling_p()], [hotelling_radius()], [hotelling_region_2d()],
#' [hotelling_projection()] and [hotelling_volume()] give the confidence
#' region exactly, in any dimension.
#'
#' The region is two-sided, star-shaped about the difference in means, and
#' close to the classical Hotelling ellipsoid. Under correlated outcomes it
#' is much smaller in volume than the rectangle of Bonferroni intervals,
#' but its interval for a single outcome is longer than Bonferroni's.
#' It is a region for a constant shift: unlike the one-sided sets of
#' [npc_shift_p()], it has no reading when effects vary between units.
#'
#' The design must be complete randomization: `perm_set` holds relabellings
#' of all units with a fixed number treated (see [relabel_set()] without
#' strata). The observed within-group sums of squares and products matrix
#' must be nonsingular: at least `d + 2` units, no outcome constant within
#' both groups, no outcome a linear combination of the others. With exactly
#' `d + 2` units the test is valid but every relabelling's set is a slab
#' between two parallel planes, and the region is unbounded in some
#' directions; it needs more units than that to be useful.
#'
#' With `weight` the statistic is instead `D' weight D`, D the difference
#' in means. This is exact only if `weight` is fixed before the outcomes
#' and labels of this experiment are seen. A weight computed from the
#' observed groups (such as the inverse of the observed within-group
#' covariance) does not give an exact test.
#'
#' @param df A data frame with no missing values in the columns used
#' @param group_col The name of the column in df that corresponds to the group label
#' @param outcome_cols The names of the outcome columns
#' @param perm_set Matrix of relabellings, one per row (see [relabel_set()])
#' @param treatment_value The group label that counts as treated; default is
#'   the first label in df, as in [permutation_test()]. The region does not
#'   depend on it except for the sign of `theta`.
#' @param weight Optional fixed positive definite matrix, one row and column
#'   per outcome; default `NULL` is the Hotelling statistic
#' @param strata_col Must be `NULL`: stratified designs are not supported
#' @return A list of classes `hotelling_lines` and `effect_f_lines`:
#'   `estimate` (difference in means), `root` (theta = estimate + root w),
#'   and one row per relabelling of `const`, `linear` and `curve`, the
#'   coefficients of q(w) = const - 2 linear' w - w' curve w. Also `same`
#'   (relabellings equal to the observed labelling or its mirror image,
#'   which count at every theta), the ellipsoid form of each quadratic
#'   (`centre`, `inverse`, `size`; `size = Inf` for an unbounded set),
#'   `moved`, `kappa`, `n` and `within` (observed pooled covariance).
#' @export
#' @examples
#' set.seed(1)
#' data <- data.frame(group = rep(1:2, each = 15))
#' data$y1 <- rnorm(30) + (data$group == 1)
#' data$y2 <- 0.9 * data$y1 + sqrt(0.19) * rnorm(30)
#' perm_set <- relabel_set(data, "group", reps = 199)
#' lines <- hotelling_lines(data, "group", c("y1", "y2"), perm_set, treatment_value = 1)
#' hotelling_p(lines, c(1, 0.9))
#' hotelling_radius(lines, rbind(c(1, 0), c(1, 1), c(1, -1)))
#' hotelling_projection(lines, c(1, -1))
hotelling_lines <- function(df, group_col, outcome_cols, perm_set,
                            treatment_value = unique(df[[group_col]])[1],
                            weight = NULL, strata_col = NULL){
  if(!is.null(strata_col))
    stop("hotelling_lines() is for complete randomization; stratified designs are not supported")
  Y <- as.matrix(df[outcome_cols])
  stopifnot(!anyNA(Y), ncol(perm_set) == nrow(df))
  z <- (df[[group_col]] == treatment_value) + 0
  labelled <- (perm_set == treatment_value) + 0        # N x n
  n <- nrow(Y)
  d <- ncol(Y)
  n1 <- sum(z)
  n0 <- n - n1
  if(n1 < 1 || n0 < 1) stop("both groups need at least one unit")
  if(any(rowSums(labelled) != n1))
    stop("every relabelling must treat as many units as the observed labelling")
  kappa <- n1 * n0 / n

  estimate <- colMeans(Y[z == 1, , drop = FALSE]) - colMeans(Y[z == 0, , drop = FALSE])
  # Residual table: the estimate removed from the treated, columns centred.
  # Its cross-product E is the within-group SSCP matrix; it is free of theta.
  R <- scale(Y - outer(z, estimate), center = TRUE, scale = FALSE)
  E <- crossprod(R)
  if(is.null(weight)){
    if(qr(R, tol = 1e-9)$rank < d)
      stop("the within-group sums of squares and products matrix is singular: ",
           "too few units, or an outcome that is constant within both groups ",
           "or a linear combination of the others")
    root <- t(chol(E))
  } else {
    weight <- as.matrix(weight)
    stopifnot(dim(weight) == c(d, d), isSymmetric(unname(weight)))
    half <- tryCatch(chol(weight), error = function(e)
      stop("`weight` must be a positive definite matrix"))
    root <- backsolve(half, diag(d))                   # root' weight root = I
  }

  moved <- n1 - as.vector(labelled %*% z)              # treated units relabelled control
  c_j <- 1 - moved / kappa                             # D_j(theta) = D_j(estimate) - c_j (theta - estimate)
  g <- (labelled %*% R) / kappa                        # difference in means of R under j
  h <- t(solve(root, t(g)))                            # N x d
  if(d == 1) h <- matrix(h, ncol = 1)
  const <- rowSums(h^2)
  linear <- c_j * h
  # a_j >= 0 in exact arithmetic (Cauchy-Schwarz), and a_j = 0 does occur
  # (always when n = d + 2); rounding leaves about 1e-13 either side of 0
  a <- if(is.null(weight)) 1 - c_j^2 - kappa * const else 1 - c_j^2
  a[a < 1e-10] <- 0
  # curve_j = a_j I + kappa h_j h_j', stored by row as as.vector of the matrix
  eye <- as.vector(diag(d))
  hh <- h[, rep(seq_len(d), each = d), drop = FALSE] * h[, rep(seq_len(d), d), drop = FALSE]
  curve <- outer(a, eye) + if(is.null(weight)) kappa * hh else 0

  # The observed labelling again (nobody moved) or its mirror image (everybody
  # moved; equal groups only): the statistic equals the observed one at every
  # theta. Make that exact.
  same <- moved == 0 | (moved == n1 & n1 == n0)
  const[same] <- 0
  linear[same, ] <- 0
  curve[same, ] <- 0

  # Ellipsoid form {(w - centre)' curve (w - centre) <= size} when a_j > 0:
  # centre = -c h / (1 - c^2), size = |h|^2 / (1 - c^2), and
  # curve^-1 = (I - kappa h h' / (1 - c^2)) / a. A set with a_j = 0 contains
  # whole lines; it is given size Inf (no bound from it).
  bounded <- !same & a > 0
  spread <- 1 - c_j^2
  centre <- -linear / spread
  size <- const / spread
  inverse <- if(is.null(weight)) (outer(rep(1, length(a)), eye) - kappa * hh / spread) / a else
    outer(1 / a, eye)
  centre[!bounded, ] <- 0
  size[!bounded] <- Inf
  inverse[!bounded, ] <- NA

  structure(list(estimate = estimate, root = root, const = const, linear = linear,
                 curve = curve, same = same, centre = centre, inverse = inverse,
                 size = size, moved = moved, kappa = kappa, n = n,
                 within = E / (n - 2)),
            class = c("hotelling_lines", "effect_f_lines"))
}


#' Permutation Hotelling p-value at one shift
#'
#' @param lines Output of [hotelling_lines()]
#' @param shift One shift value per outcome
#' @return (1 + number of relabellings whose statistic is at least the
#'   observed one) / (1 + number of relabellings). Ties count. It is 1 at
#'   the difference in means and never increases along a ray from it.
#' @export
hotelling_p <- function(lines, shift){
  stopifnot(inherits(lines, "hotelling_lines"), length(shift) == length(lines$estimate))
  w <- as.vector(solve(lines$root, shift - lines$estimate))
  q <- lines$const - 2 * lines$linear %*% w - lines$curve %*% as.vector(outer(w, w))
  # (1 + TIE) T2_j >= (1 - TIE) T2_observed, written in terms of q
  counts <- q * (1 + TIE) >= -2 * TIE * sum(w^2) | lines$same
  (1 + sum(counts)) / (length(lines$const) + 1)
}


#' How far the Hotelling region reaches from the difference in means
#'
#' Along the ray `estimate + t * direction`, t >= 0, the p-value of
#' [hotelling_p()] never increases, so the 1 - alpha region is exactly the
#' stretch `0 <= t <= radius`. The radius is the k-th largest of N roots of
#' quadratics, one per relabelling, k = floor(alpha (N + 1)).
#'
#' @param lines Output of [hotelling_lines()]
#' @param directions Matrix with one direction per row (or one vector), in
#'   the units of the outcomes
#' @param alpha Significance level
#' @return One radius per direction, in multiples of the direction given;
#'   `Inf` if the region is unbounded there (alpha below 1 / (N + 1), or too
#'   many relabellings that equal the observed labelling or its mirror)
#' @export
hotelling_radius <- function(lines, directions, alpha = 0.05){
  stopifnot(inherits(lines, "hotelling_lines"))
  effect_radius(lines, directions, alpha)
}


#' Certified inner and outer polygons for the Hotelling region of two outcomes
#'
#' The plane is cut into `sectors` sectors at the difference in means. In
#' each sector one triangle inside the region and one containing the part
#' of the region in the sector are found, using only that every
#' relabelling's set is convex and contains the difference in means (the
#' construction of [effect_region_2d()]).
#'
#' @param lines Output of [hotelling_lines()] with two outcomes
#' @param alpha Significance level
#' @param sectors Number of sectors
#' @return As [effect_region_2d()]: `rays` (exact boundary points), `inner`
#'   and `outer` (polygons as two-column matrices of corners, three per
#'   sector, the first being the difference in means), `area_inner`,
#'   `area_outer`, `area_rays` and `gap = area_outer / area_inner - 1`
#' @export
hotelling_region_2d <- function(lines, alpha = 0.05, sectors = 360){
  stopifnot(inherits(lines, "hotelling_lines"))
  effect_region_2d(lines, alpha, sectors)
}


#' Range of a contrast of the shifts over the Hotelling region
#'
#' Bounds the interval `{sum(a * theta) : p(theta) > alpha}` from outside
#' and from inside. Outside: a point of the region lies in at least k of
#' the relabellings' ellipsoids, so `sum(a * theta)` is at most the k-th
#' largest of the ellipsoids' own maxima. Inside: exact boundary points on
#' rays. With `tol`, directions are searched until the two differ by at
#' most `tol` times the inner half-length (see [effect_projection()]).
#'
#' The outer intervals for any number of contrasts hold simultaneously with
#' confidence 1 - alpha, as they all follow from the one region.
#'
#' @param lines Output of [hotelling_lines()]
#' @param a One coefficient per outcome
#' @param alpha Significance level
#' @param tol Relative gap at which the search stops; `NULL` for no search
#' @param max_cones Most cones of directions the search may examine per end
#' @return `c(lower_outer, lower_inner, upper_inner, upper_outer)`: the true
#'   range lies between the inner and the outer interval
#' @export
hotelling_projection <- function(lines, a, alpha = 0.05, tol = NULL, max_cones = 5000){
  stopifnot(inherits(lines, "hotelling_lines"), length(a) == length(lines$estimate))
  effect_projection(lines, a, alpha, tol, max_cones)
}


#' Volume of the Hotelling region
#'
#' The region is star-shaped, so its volume is the volume of the unit ball
#' times the average of radius^d over directions (in the coordinates in
#' which the observed within-group covariance is the identity), times a
#' scale factor.
#'
#' One outcome: the exact length. Two outcomes: `directions` sectors and
#' the certified polygons of [hotelling_region_2d()]; the volume returned
#' is the area of the polygon through the exact boundary points and
#' `error` is half the gap between the certified areas, so the true area
#' is within `lower` and `upper`. Three or more: `directions` random
#' directions; `error` is the Monte Carlo standard error, not a bound.
#'
#' @param lines Output of [hotelling_lines()]
#' @param alpha Significance level
#' @param directions Number of sectors (two outcomes) or of random
#'   directions (three or more)
#' @return `c(volume, error, lower, upper)`. `lower` and `upper` are
#'   certified for one and two outcomes and `volume -+ 2 error` otherwise.
#'   All `Inf` if the region is unbounded.
#' @export
hotelling_volume <- function(lines, alpha = 0.05, directions = 2000){
  stopifnot(inherits(lines, "hotelling_lines"))
  d <- length(lines$estimate)
  if(d == 1){
    length <- sum(effect_radius(lines, rbind(1, -1), alpha))
    return(c(volume = length, error = 0, lower = length, upper = length))
  }
  if(d == 2){
    region <- effect_region_2d(lines, alpha, directions)
    return(c(volume = region$area_rays, error = (region$area_outer - region$area_inner) / 2,
             lower = region$area_inner, upper = region$area_outer))
  }
  V <- matrix(stats::rnorm(directions * d), directions)
  V <- V / sqrt(rowSums(V^2))                          # uniform on the sphere, w coordinates
  r <- effect_radius(lines, V %*% t(lines$root), alpha)
  scale <- pi^(d / 2) / gamma(d / 2 + 1) * abs(det(lines$root))
  volume <- scale * mean(r^d)
  error <- scale * stats::sd(r^d) / sqrt(directions)
  c(volume = volume, error = error, lower = volume - 2 * error, upper = volume + 2 * error)
}
