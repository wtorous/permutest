# Exact confidence regions for the linear effect model, without boxes.
#
# Model. Y_i(1) = Y_i(0) + u_i' eta, with u_i a known vector of modifiers
# (row i of U; first entry 1). At a hypothesised eta every unit's control
# outcome is known: Y - (treated) * U eta.
#
# Statistic (randomization F). Residualise the imputed control outcomes on
# `adjust` (default U): e(eta). For labelling j the statistic is the part of
# e(eta) explained by the interaction columns of that labelling,
#
#     Q_j(eta) = || projection of e(eta) on span(M D_j U) ||^2,
#
# M = residual maker of `adjust`, D_j = diagonal 0/1 matrix of labelling j.
# It orders the labellings exactly as the F statistic for the interaction
# terms does.
#
# Coordinates. Write eta = estimate + root %*% w, where the estimate is the
# least-squares coefficient of the interaction terms and `root` is chosen so
# that Q_observed = |w|^2. Then for every relabelling j
#
#     q_j(w) = Q_j - Q_observed = const_j - 2 linear_j' w - w' curve_j w,
#
# with const_j >= 0 and curve_j positive semidefinite. So the set where
# relabelling j counts, {q_j >= 0}, is convex and contains w = 0, and along
# the ray t * w it is the interval [0, t_j(w)]. The region {p > alpha} is the
# set of points lying in at least k = floor(alpha (N + 1)) of these N sets.
#
# Counting rule: p = (1 + number of relabellings with Q_j >= Q_observed)
# / (N + 1), which for one statistic is the rule that ranks all N + 1
# labellings together.


#' Quadratic coefficients of the randomization F statistic for a linear effect model
#'
#' For the model in which the effect on unit i is `sum(U[i, ] * eta)`. Each
#' relabelling's comparison with the observed labelling is a quadratic in
#' eta; this function returns its coefficients, from which
#' [effect_radius()], [effect_region_2d()], [effect_projection()] and
#' [effect_band()] compute the confidence region exactly, in any dimension.
#'
#' The test is exact when `U` and `adjust` are fixed before the labels are
#' seen (covariates and block indicators, not outcomes or labels). Blocked
#' designs: draw `perm_set` within blocks and put the block indicators in
#' `adjust`.
#'
#' Only p by p matrices are formed for each relabelling: time is of order
#' N n p (p + c) + N p^3 and memory N p^2, for N relabellings, n units,
#' p parameters and c columns of `adjust`.
#'
#' @param df A data frame with no missing values in the columns used
#' @param group_col The name of the column in df that corresponds to the group label
#' @param outcome_col The name of the outcome column
#' @param U Matrix of modifiers, one row per row of df and one column per
#'   parameter, e.g. `cbind(1, x - mean(x))`
#' @param perm_set Matrix of relabellings, one per row (see [relabel_set()])
#' @param adjust Matrix of covariates the outcome is residualised on;
#'   default `U`. Include a column of ones.
#' @param treatment_value The group label that counts as treated; default is
#'   the first label in df, as in [permutation_test()]
#' @return A list of class `effect_f_lines`: `estimate` (least-squares
#'   estimate of eta), `root` (eta = estimate + root w), and one row per
#'   relabelling of `const`, `linear` and `curve`, the coefficients of
#'   q(w) = const - 2 linear' w - w' curve w. Also `same` (relabellings whose
#'   statistic equals the observed one at every eta), the ellipsoid form of
#'   each quadratic (`centre`, `inverse`, `size`), and `residual_ss`,
#'   `residual_df` of the least-squares fit.
#' @export
#' @examples
#' set.seed(1)
#' data <- data.frame(group = rep(1:2, each = 20), x = rnorm(40))
#' data$y <- rnorm(40) + (data$group == 1) * (1 + 0.5 * data$x)
#' U <- cbind(1, data$x - mean(data$x))
#' perm_set <- relabel_set(data, "group", reps = 199)
#' lines <- effect_f_lines(data, "group", "y", U, perm_set, treatment_value = 1)
#' effect_p(lines, c(1, 0.5))
#' effect_radius(lines, rbind(c(1, 0), c(0, 1)))
effect_f_lines <- function(df, group_col, outcome_col, U, perm_set, adjust = U,
                           treatment_value = unique(df[[group_col]])[1]){
  U <- as.matrix(U)
  adjust <- as.matrix(adjust)
  y <- df[[outcome_col]]
  stopifnot(!anyNA(y), !anyNA(U), ncol(perm_set) == nrow(df), nrow(U) == nrow(df))
  treated <- (df[[group_col]] == treatment_value) + 0
  labelled <- (perm_set == treatment_value) + 0        # N x n
  p <- ncol(U)
  N <- nrow(labelled)

  # Residualise on `adjust`; X = M D U, so that e(eta) = M y - X eta
  adjust_fit <- qr(adjust)
  basis <- qr.Q(adjust_fit)[, seq_len(adjust_fit$rank), drop = FALSE]
  residual <- function(v) v - basis %*% crossprod(basis, v)
  X <- residual(treated * U)
  fit <- qr(X)
  if(fit$rank < p) stop("both groups must have full-rank modifiers")
  estimate <- qr.coef(fit, residual(y))
  eps <- as.vector(residual(y) - X %*% estimate)       # least-squares residual
  root <- backsolve(qr.R(fit), diag(p))                # X root has orthonormal columns
  Xw <- X %*% root

  # Sums over the units each relabelling labels treated (all N at once):
  #   c_j = U' D_j eps,  A_j = U' D_j Xw,  G_j = U' D_j U,  F_j = basis' D_j U
  c_all <- labelled %*% (U * eps)                      # N x p
  A_all <- lapply(seq_len(p), function(k) labelled %*% (U[, k] * Xw))     # row k of A_j
  G_all <- lapply(seq_len(p), function(k) labelled %*% (U[, k] * U))      # row k of G_j
  F_all <- lapply(seq_len(p), function(k) labelled %*% (U[, k] * basis))  # column k of F_j

  const <- numeric(N)
  size <- rep(Inf, N)
  linear <- centre <- matrix(0, N, p)
  curve <- matrix(0, N, p^2)
  inverse <- matrix(NA_real_, N, p^2)
  for(j in seq_len(N)){
    A <- t(sapply(A_all, function(rows) rows[j, ]))
    G <- t(sapply(G_all, function(rows) rows[j, ]))
    Fj <- sapply(F_all, function(rows) rows[j, ])
    # K = (M D_j U)'(M D_j U); the projection is B K^+ B' with B = M D_j U
    K_inv <- pseudo_inverse(G - crossprod(matrix(Fj, ncol = p)))
    const[j] <- sum(c_all[j, ] * (K_inv %*% c_all[j, ]))
    linear[j, ] <- crossprod(A, K_inv %*% c_all[j, ])
    P <- diag(p) - crossprod(A, K_inv %*% A)
    P <- (P + t(P)) / 2
    curve[j, ] <- P
    # Ellipsoid form {(w - centre)' P (w - centre) <= size}, when P is invertible
    if(min(eigen(P, symmetric = TRUE, only.values = TRUE)$values) > 1e-10){
      P_inv <- solve(P)
      inverse[j, ] <- P_inv
      centre[j, ] <- -P_inv %*% linear[j, ]
      size[j] <- const[j] + sum(linear[j, ] * (P_inv %*% linear[j, ]))
    }
  }

  # A relabelling whose interaction columns span the same space as the
  # observed ones (the observed labelling again, or its mirror image) has
  # q = 0 everywhere: make that exact.
  same <- rowSums(abs(curve)) <= 1e-9
  const[same] <- 0
  linear[same, ] <- 0
  curve[same, ] <- 0

  structure(list(estimate = as.vector(estimate), root = root, const = pmax(const, 0),
                 linear = linear, curve = curve, same = same,
                 centre = centre, inverse = inverse, size = size,
                 residual_ss = sum(eps^2), residual_df = nrow(U) - ncol(basis) - p),
            class = "effect_f_lines")
}


# Inverse of a symmetric positive semidefinite matrix on its range
pseudo_inverse <- function(K){
  e <- eigen((K + t(K)) / 2, symmetric = TRUE)
  keep <- e$values > 1e-10 * max(e$values, 1e-300)
  V <- e$vectors[, keep, drop = FALSE]
  V %*% (t(V) / e$values[keep])
}


# How many relabellings must count for p > alpha
rejection_count <- function(lines, alpha) floor(alpha * (length(lines$const) + 1) + 1e-9)

# Parameter-space directions (rows) in the w coordinates
to_w <- function(lines, directions){
  directions <- matrix(directions, ncol = length(lines$estimate))
  directions %*% t(solve(lines$root))
}

# The k-th largest entry of each row
kth_largest <- function(x, k){
  if(k < 1) return(rep(Inf, nrow(x)))
  if(k > ncol(x)) return(rep(0, nrow(x)))
  at <- ncol(x) - k + 1
  unname(apply(x, 1, function(row) sort(row, partial = at)[at]))
}

# Where each ray t * w (rows of W) leaves each relabelling's set:
# the largest t with const - 2 t (linear' w) - t^2 (w' curve w) >= 0.
ray_ends <- function(lines, W){
  p <- ncol(W)
  beta <- W %*% t(lines$linear)                                  # rays x N
  WW <- W[, rep(seq_len(p), each = p), drop = FALSE] * W[, rep(seq_len(p), p), drop = FALSE]
  P <- WW %*% t(lines$curve)
  # w' curve w = 0 means the whole line through the estimate stays in the
  # set (then linear' w = 0 as well): no end. Rounding leaves about 1e-16.
  flat <- P <= 1e-12 * rowSums(W^2)
  P <- pmax(P, 0)
  const <- matrix(lines$const, nrow(W), length(lines$const), byrow = TRUE)
  s <- sqrt(beta^2 + const * P)
  # Two forms of the same root, each used where it loses no digits
  t <- ifelse(beta <= 0, (s - beta) / P, const / (beta + s))
  t[flat] <- Inf
  t
}


#' Randomization F p-value at one value of the effect parameters
#'
#' @param lines Output of [effect_f_lines()]
#' @param eta One value per parameter
#' @return (1 + number of relabellings whose statistic is at least the
#'   observed one) / (1 + number of relabellings)
#' @noRd
effect_f_p <- function(lines, eta){
  w <- as.vector(solve(lines$root, eta - lines$estimate))
  q <- lines$const - 2 * lines$linear %*% w - lines$curve %*% as.vector(outer(w, w))
  # (1 + TIE) Q_j >= (1 - TIE) Q_observed, with Q_observed = |w|^2
  counts <- q * (1 + TIE) >= -2 * TIE * sum(w^2) | lines$same
  (1 + sum(counts)) / (length(lines$const) + 1)
}


#' How far the confidence region reaches from the estimate in given directions
#'
#' Along the ray `estimate + t * direction`, t >= 0, the p-value never
#' increases, and the 1 - alpha region is exactly the stretch
#' `0 <= t <= radius`. The radius is the k-th largest of N roots of
#' quadratics, one per relabelling, k = floor(alpha (N + 1)).
#'
#' @param lines Output of [effect_f_lines()]
#' @param directions Matrix with one direction per row (or one vector)
#' @param alpha Significance level
#' @return One radius per direction; `Inf` if the region is unbounded there
#' @export
effect_radius <- function(lines, directions, alpha = 0.05){
  W <- to_w(lines, directions)
  k <- rejection_count(lines, alpha)
  radius <- numeric(nrow(W))
  chunks <- split(seq_len(nrow(W)), ceiling(seq_len(nrow(W)) / 2000))
  for(rows in chunks)
    radius[rows] <- kth_largest(ray_ends(lines, W[rows, , drop = FALSE]), k)
  radius
}


#' Certified inner and outer polygons for a two-parameter confidence region
#'
#' The plane is cut into `sectors` sectors at the estimate. In each sector
#' two triangles with a corner at the estimate are found: one inside the
#' region and one containing the part of the region in the sector. They use
#' only that each relabelling's set is convex: it contains the triangle
#' spanned by its end points on the two bounding rays, and lies below its
#' tangents there.
#'
#' @param lines Output of [effect_f_lines()] with two parameters
#' @param alpha Significance level
#' @param sectors Number of sectors
#' @return A list: `rays` (points of the region's boundary, exact, one per
#'   bounding ray), `inner` and `outer` (polygons as two-column matrices of
#'   corners; three per sector, the first being the estimate), `area_inner`,
#'   `area_outer`, `area_rays` (area of the polygon through `rays`) and
#'   `gap = area_outer / area_inner - 1`.
#' @export
effect_region_2d <- function(lines, alpha = 0.05, sectors = 360){
  stopifnot(length(lines$estimate) == 2)
  k <- rejection_count(lines, alpha)
  angle <- 2 * pi * (0:sectors) / sectors
  V <- cbind(cos(angle), sin(angle))                  # rays, in w coordinates
  ends <- ray_ends(lines, V)                          # rays x N
  half <- pi / sectors                                # half a sector's angle

  inner <- outer <- numeric(sectors)
  for(s in seq_len(sectors)){
    t1 <- ends[s, ]
    t2 <- ends[s + 1, ]
    # Inside: the triangle (0, r v1, r v2) lies in every set with t1, t2 >= r
    inner[s] <- kth_largest(rbind(pmin(t1, t2)), k)
    # Outside: on the sector, set j lies below its two tangents; find the
    # largest a1 + a2 over points a1 v1 + a2 v2 below both.
    outer[s] <- kth_largest(rbind(tangent_reach(lines, V[s, ], V[s + 1, ], t1, t2)), k)
  }

  to_eta <- function(w) sweep(w %*% t(lines$root), 2, lines$estimate, "+")
  corners <- function(r1, r2){                        # three corners per sector
    w <- rbind(0 * V[-1, ], r1 * V[-(sectors + 1), ], r2 * V[-1, ])
    to_eta(w[as.vector(t(matrix(seq_len(3 * sectors), sectors))), , drop = FALSE])
  }
  radius <- kth_largest(ends, k)
  scale <- abs(det(lines$root))
  list(rays = to_eta(radius * V),
       inner = corners(inner, inner), outer = corners(outer, outer),
       area_inner = scale * sum(inner^2) * sin(2 * half) / 2,
       area_outer = scale * sum(outer^2) * sin(2 * half) / 2,
       area_rays  = scale * sum(radius[-1] * radius[-(sectors + 1)]) * sin(2 * half) / 2,
       gap = sum(outer^2) / sum(inner^2) - 1)
}


# For every relabelling: the largest a1 + a2 over points x = a1 v1 + a2 v2
# (a1, a2 >= 0) below the tangents of its set at t1 v1 and at t2 v2.
# Tangent at x_l = t_l v_l: n_l' x <= n_l' x_l, with n_l = curve x_l + linear.
tangent_reach <- function(lines, v1, v2, t1, t2){
  # curve is stored by row as (P11, P21, P12, P22); P is symmetric
  normal <- function(t, v)
    t * cbind(lines$curve[, 1] * v[1] + lines$curve[, 3] * v[2],
              lines$curve[, 2] * v[1] + lines$curve[, 4] * v[2]) + lines$linear
  finite <- is.finite(t1) & is.finite(t2)
  t1f <- ifelse(finite, t1, 0)
  t2f <- ifelse(finite, t2, 0)
  n1 <- normal(t1f, v1)
  n2 <- normal(t2f, v2)
  N11 <- n1 %*% v1; N12 <- n1 %*% v2; N21 <- n2 %*% v1; N22 <- n2 %*% v2
  c1 <- t1f * N11
  c2 <- t2f * N22
  det <- N11 * N22 - N12 * N21
  a1 <- (c1 * N22 - N12 * c2) / det                   # where the two tangents meet
  a2 <- (N11 * c2 - N21 * c1) / det
  meet <- ifelse(is.finite(a1 + a2) & a1 >= 0 & a2 >= 0, a1 + a2, 0)
  reach <- pmax(t1f, t2f, meet)
  unbounded <- !finite | N11 <= 0 | N22 <= 0 | (N12 < 0 & N21 < 0 & det <= 0)
  reach[unbounded] <- Inf
  as.vector(reach)
}


#' Range of a linear combination of the effect parameters over the confidence region
#'
#' Bounds the interval `{sum(a * eta) : p(eta) > alpha}` from inside and
#' from outside. Outside: a point of the region lies in at least k of the
#' relabellings' convex sets, so `sum(a * eta)` is at most the k-th largest
#' of their maxima of `sum(a * eta)`. Inside: the exact boundary point on
#' any ray. With `tol`, directions are searched by branch and bound until
#' outer and inner ends differ by at most `tol` times the inner half-length.
#'
#' The outer intervals for several `a` hold simultaneously with confidence
#' 1 - alpha: they are all implied by the one region.
#'
#' @param lines Output of [effect_f_lines()]
#' @param a One coefficient per parameter
#' @param alpha Significance level
#' @param tol Relative gap at which the search stops; `NULL` for no search
#' @param max_cones Most cones of directions the search may examine per end
#' @return `c(lower_outer, lower_inner, upper_inner, upper_outer)` and, as
#'   attribute `cones`, the number of cones examined at the two ends
#' @export
effect_projection <- function(lines, a, alpha = 0.05, tol = NULL, max_cones = 5000){
  a_w <- as.vector(crossprod(lines$root, a))          # sum(a * eta) = a' estimate + a_w' w
  up <- support_bounds(lines, a_w, alpha, tol, max_cones)
  down <- support_bounds(lines, -a_w, alpha, tol, max_cones)
  middle <- sum(a * lines$estimate)
  structure(c(lower_outer = middle - down[["outer"]], lower_inner = middle - down[["inner"]],
              upper_inner = middle + up[["inner"]], upper_outer = middle + up[["outer"]]),
            cones = c(down[["cones"]], up[["cones"]]))
}


# Largest value of g' w over each relabelling's set (its support function)
set_reach <- function(lines, g){
  p <- length(g)
  spread <- lines$inverse %*% as.vector(outer(g, g))
  reach <- lines$centre %*% g + sqrt(pmax(lines$size * spread, 0))
  reach[!is.finite(reach)] <- Inf
  as.vector(reach)
}

# Inner and outer bounds on sup{g' w : w in the region}
support_bounds <- function(lines, g, alpha, tol, max_cones){
  p <- length(g)
  k <- rejection_count(lines, alpha)
  reach <- set_reach(lines, g)
  outer <- kth_largest(rbind(reach), k)
  if(!is.finite(outer)) return(c(inner = Inf, outer = Inf, cones = 0))

  # Rays to try: g itself, and towards the points where the sets whose reach
  # is near the k-th largest attain it
  near <- order(reach, decreasing = TRUE)[max(1, k - 10):min(length(reach), k + 10)]
  near <- near[is.finite(reach[near])]
  spread <- as.vector(lines$inverse[near, , drop = FALSE] %*% as.vector(outer(g, g)))
  tops <- lines$centre[near, , drop = FALSE] + sqrt(lines$size[near] / spread) *
    (matrix(lines$inverse[near, ], ncol = p^2) %*% kronecker(diag(p), g))
  W <- rbind(g, tops)
  W <- W / sqrt(rowSums(W^2))
  inner <- max(0, kth_largest(ray_ends(lines, W), k) * (W %*% g))
  cones <- 0

  if(!is.null(tol)){
    # Branch and bound over cones of directions. Start from the 2^p cones
    # spanned by +-(axes of a frame whose first axis is g); always split the
    # cone with the largest upper bound, across its widest pair of edges.
    frame <- qr.Q(qr(cbind(g, diag(p))))[, seq_len(p), drop = FALSE]
    queue <- list()
    bound <- numeric(0)
    settled <- 0                     # largest bound among cones set aside
    add <- function(V){
      b <- cone_bounds(lines, V, g, reach, k)
      cones <<- cones + 1
      inner <<- max(inner, b[["inner"]])
      if(b[["outer"]] > inner * (1 + tol)){
        queue[[length(queue) + 1]] <<- V
        bound[length(queue)] <<- b[["outer"]]
      } else settled <<- max(settled, b[["outer"]])
    }
    for(signs in 0:(2^p - 1)){
      s <- ifelse(bitwAnd(signs, 2^(seq_len(p) - 1)) > 0, -1, 1)
      add(frame %*% diag(s, p))
    }
    while(length(queue) > 0 && cones < max_cones){
      top <- which.max(bound)
      if(bound[top] <= inner * (1 + tol)) break
      V <- queue[[top]]
      queue[[top]] <- NULL
      bound <- bound[-top]
      cosines <- crossprod(V)
      cosines[lower.tri(cosines, diag = TRUE)] <- Inf
      pair <- arrayInd(which.min(cosines), dim(cosines))      # widest pair of edges
      mid <- V[, pair[1]] + V[, pair[2]]
      mid <- mid / sqrt(sum(mid^2))
      for(side in pair){
        child <- V
        child[, side] <- mid
        add(child)
      }
    }
    # every direction is in a cone still queued or in one set aside
    outer <- min(outer, max(settled, bound))
  }
  c(inner = inner, outer = outer, cones = cones)
}

# Bounds on g' w over the part of the region in the cone spanned by the
# columns of V (unit vectors). Inner: the region's exact end on each edge.
# Outer: for edge l, set j lies below its tangent at its end x_l on that
# edge, n_l' w <= n_l' x_l =: c_l. Write M[l, e] = n_l' v_e. Any weights
# lambda >= 0 with sum_l lambda_l M[l, e] >= g' v_e for every edge e give
# g' w <= sum_l lambda_l n_l' w <= sum_l lambda_l c_l on the cone.
#   One tangent: lambda_l = max_e (g' v_e / M[l, e]), if row l of M is positive.
#   All tangents: lambda solving M' lambda = g' V (the point where the
#   tangents meet), made non-negative and rescaled so that it qualifies.
# The k-th largest over the sets of the best such bound (and of the set's
# own reach) bounds g' w on the region in the cone.
cone_bounds <- function(lines, V, g, reach, k){
  p <- length(g)
  gain <- as.vector(crossprod(V, g))                  # g' v for each edge
  ends <- ray_ends(lines, t(V))                       # edges x N
  inner <- max(0, kth_largest(ends, k) * gain)
  if(all(gain <= 0)) return(c(inner = inner, outer = 0))
  upper <- reach
  M <- vector("list", p)
  height <- matrix(0, length(reach), p)               # c_l, one column per edge
  usable <- rep(TRUE, length(reach))
  for(l in seq_len(p)){
    t <- ends[l, ]
    ok <- is.finite(t)
    t[!ok] <- 0
    Pv <- lines$curve %*% kronecker(diag(p), V[, l])  # curve_j v_l, one row per j
    n <- t * Pv + lines$linear                        # normal of the tangent at t v_l
    nV <- n %*% V                                     # n' v for each edge
    theta <- 0
    for(edge in seq_len(p)){
      theta <- pmax(theta, gain[edge] / nV[, edge])
      ok <- ok & nV[, edge] > 0
    }
    M[[l]] <- nV
    height[, l] <- t * nV[, l]
    usable <- usable & ok
    upper <- pmin(upper, ifelse(ok, theta * height[, l], Inf))
  }
  # All tangents together, for the sets that decide the k-th largest
  for(j in which(usable & upper >= kth_largest(rbind(upper), k))){
    Mj <- t(sapply(M, function(nV) nV[j, ]))
    lambda <- tryCatch(solve(t(Mj), gain), error = function(e) NULL)
    if(is.null(lambda)) next
    lambda <- pmax(lambda, 0)
    covered <- as.vector(crossprod(Mj, lambda))
    if(all(covered > 0))
      upper[j] <- min(upper[j], max(gain / covered, 0) * sum(lambda * height[j, ]))
  }
  c(inner = inner, outer = kth_largest(rbind(upper), k))
}


#' Simultaneous confidence band for the effect as a function of the modifiers
#'
#' For each row u of `U_new`, the range of the effect `sum(u * eta)` over
#' the 1 - alpha confidence region (see [effect_projection()]). Because all
#' the intervals come from one region, with probability at least 1 - alpha
#' the true effect `sum(u * eta)` lies in the outer interval for every u at
#' once, whatever and however many rows are asked for.
#'
#' @param lines Output of [effect_f_lines()]
#' @param U_new Matrix of modifier values, one row per point of the band
#'   (same columns and centring as `U`)
#' @param alpha,tol,max_cones As in [effect_projection()]
#' @return A data frame with one row per row of `U_new`: `estimate`,
#'   `lower_outer`, `lower_inner`, `upper_inner`, `upper_outer`
#' @export
effect_band <- function(lines, U_new, alpha = 0.05, tol = NULL, max_cones = 5000){
  U_new <- matrix(U_new, ncol = length(lines$estimate))
  band <- t(apply(U_new, 1, function(u) effect_projection(lines, u, alpha, tol, max_cones)))
  data.frame(estimate = as.vector(U_new %*% lines$estimate), band)
}
