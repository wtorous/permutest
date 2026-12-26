# Confidence sets for a constant shift on several outcomes, by inverting the
# NPC test of npc() over boxes of shift values.
#
# Notation. Treated minus control shift theta = (theta_1, ..., theta_d).
# For outcome i and relabelling j, eq. 18 makes the statistic a line in theta_i:
#
#     T_ji(theta_i) = x_ji + theta_i * k_j
#
# x_ji = sum of outcome i over the units relabelling j calls treated,
# k_j  = number of those units that were originally control ("units moved").
# The observed labelling is the line with k = 0, so its statistic x_0i is flat.
# The treated sum orders labellings exactly as the difference in means does.
#
# Everything below is for alternative = "greater" (lower confidence bounds).
# For "less", negate the outcomes and read the set as -theta.


#' Draw a set of relabellings
#'
#' Shuffles the group labels `reps` times, within strata if `strata_col` is
#' given. The result can be passed as `perm_set` to [npc()] and to
#' [shift_lines()].
#'
#' @param df A data frame
#' @param group_col The name of the column in df that corresponds to the group label
#' @param strata_col The name of the column in df that corresponds to the strata,
#'   or NULL for an unstratified design
#' @param reps Number of relabellings
#' @param seed An integer seed value
#' @return A matrix with one relabelling per row and one column per row of df
#' @export
#' @examples
#' data <- data.frame(group = c(1, 1, 2, 2, 1, 2), block = c(1, 1, 1, 2, 2, 2))
#' relabel_set(data, "group", strata_col = "block", reps = 3, seed = 1)
relabel_set <- function(df, group_col, strata_col = NULL, reps = 1000, seed = NULL){
  if(!is.null(seed)) set.seed(seed)
  group <- df[[group_col]]
  strata <- if(is.null(strata_col)) rep(1, length(group)) else df[[strata_col]]
  units_by_stratum <- split(seq_along(group), strata)

  perm_set <- matrix(group, nrow = reps, ncol = length(group), byrow = TRUE)
  for(r in seq_len(reps)){
    for(units in units_by_stratum){
      perm_set[r, units] <- group[units[sample.int(length(units))]]
    }
  }
  perm_set
}


#' Write every relabelling's statistic as a line in the shift
#'
#' @param df A data frame with no missing values in the columns used
#' @param group_col The name of the column in df that corresponds to the group label
#' @param outcome_cols The names of the outcome columns
#' @param perm_set Matrix of relabellings, one per row (see [relabel_set()])
#' @param treatment_value The group label that counts as treated; default is
#'   the first label in df, as in [permutation_test()]
#' @return A list: `obs` (observed treated sums, one per outcome), `sums`
#'   (relabellings by outcomes matrix of treated sums), `moved` (number of
#'   units each relabelling moves from control to treatment) and `groups`
#'   (for each outcome, the same lines sorted for fast counting)
#' @export
#' @useDynLib permutest, .registration = TRUE
shift_lines <- function(df, group_col, outcome_cols, perm_set,
                        treatment_value = unique(df[[group_col]])[1]){
  y <- as.matrix(df[outcome_cols])
  stopifnot(!anyNA(y), ncol(perm_set) == nrow(df))
  treated <- df[[group_col]] == treatment_value
  perm_treated <- perm_set == treatment_value

  lines <- list(obs   = colSums(y[treated, , drop = FALSE]),
                sums  = perm_treated %*% y,
                moved = as.vector(perm_treated %*% !treated))
  lines$groups <- lapply(seq_along(outcome_cols), function(i)
    slope_groups(lines$sums[, i], lines$moved))
  lines
}


# Lines (x, k) arranged for counting: sorted by slope k and, within a slope,
# by intercept x. Lines with slope `slope[g]` are `x[(start[g] + 1):start[g + 1]]`.
# Sorting once here saves sorting again for every interval.
slope_groups <- function(x, k){
  x <- as.numeric(x)
  k <- as.numeric(k)
  list(x = x[order(k, x)], slope = sort(unique(k)),
       start = c(0L, cumsum(tabulate(match(k, sort(unique(k)))))))
}

# The sorted lines of outcome i (made on the spot for a `lines` list that
# was not built by shift_lines())
outcome_groups <- function(lines, i){
  if(is.null(lines$groups)) slope_groups(lines$sums[, i], lines$moved) else lines$groups[[i]]
}

# Compiled inner loops are used unless options(permutest.use_c = FALSE)
use_c <- function() getOption("permutest.use_c", TRUE)


# For each target line (xt, kt): how many of the lines in `groups` are at
# least as high as it at BOTH ends of the interval [a, b]. With a = b this is
# the count at one point.
#
# Line l is at least as high as the target at theta when
#     x_l >= xt + theta * (kt - k_l),
# and, both sides being linear in theta, on all of [a, b] exactly when that
# holds at a and at b. Relabellings with the same k_l share the right-hand
# side, so one sorted lookup per value of k does the count (slope groups).
count_at_least <- function(groups, xt, kt, a, b = a){
  if(use_c()) return(.Call(C_count_at_least, groups$x, groups$start, groups$slope,
                           as.numeric(xt), as.numeric(kt), a, b))
  total <- numeric(length(xt))
  for(g in seq_along(groups$slope)){
    x_group <- groups$x[seq.int(groups$start[g] + 1, groups$start[g + 1])]
    threshold <- xt + pmax(a * (kt - groups$slope[g]), b * (kt - groups$slope[g]))
    total <- total + length(x_group) -
      findInterval(threshold, x_group, left.open = TRUE)
  }
  total
}


# For each target line (xt, kt): the smallest and the largest number of lines
# at least as high as it at any single theta in [a, b] (two columns).
#
# A line that is at least as high as the target at both ends counts
# throughout; one that is so at neither end never counts. A steeper line that
# is lower at a and at least as high at b counts from the point where the two
# meet onwards ("up"); a flatter line that is at least as high at a and lower
# at b counts up to the meeting point ("down"). So the count at theta is
#     always + #{up meeting points <= theta} + #{down meeting points >= theta},
# which is largest at a meeting point, and smallest at an end of the interval
# or just after a meeting point. Meeting points closer together than `tol`
# (rounding error) are taken in whichever order widens the range.
rank_range <- function(groups, xt, kt, a, b, tol){
  if(use_c()) return(.Call(C_rank_range, groups$x, groups$start, groups$slope,
                           as.numeric(xt), as.numeric(kt), a, b, tol))
  x <- groups$x
  k <- rep(groups$slope, diff(groups$start))
  range <- matrix(0, length(xt), 2)
  for(t in seq_along(xt)){
    at_a <- x >= xt[t] - a * (k - kt[t])
    at_b <- x >= xt[t] - b * (k - kt[t])
    meet <- (xt[t] - x) / (k - kt[t])
    up   <- meet[!at_a & at_b]
    down <- meet[at_a & !at_b]
    most <- c(sapply(up,   function(theta) sum(up <= theta) + sum(down >= theta - tol)),
              sapply(down, function(theta) sum(up <= theta + tol) + sum(down >= theta)))
    least <- c(sapply(up,   function(theta) sum(up <= theta) + sum(down > theta + tol)),
               sapply(down, function(theta) sum(up <= theta - tol) + sum(down > theta)))
    range[t, ] <- sum(at_a & at_b) +
      c(min(length(up), length(down), unlist(least)), max(0, unlist(most)))
  }
  range
}


# Bounds, valid for every theta_i in [a, b], on the partial p-value of each
# relabelling and of the observed labelling for outcome i. The counting rule
# is npc()'s: a relabelling is ranked among the relabellings (itself
# included); the observed labelling against the relabellings, plus one.
#
# For the relabellings there are two versions, chosen by
# options(permutest.rank_bounds = ):
#   "ends"  (default) counts the lines at least as high at both ends (low)
#           and at either end (high);
#   "range" uses the smallest and largest count at any one theta, see
#           rank_range(). It is never looser than "ends".
partial_p_bounds <- function(lines, i, a, b){
  x <- lines$sums[, i]
  k <- lines$moved
  reps <- length(k)
  groups <- outcome_groups(lines, i)

  if(a == b){
    perm_low <- perm_high <- count_at_least(groups, x, k, a)
  } else if(getOption("permutest.rank_bounds", "ends") == "range"){
    tol <- 1e-13 * (max(abs(x)) + max(k) * max(abs(a), abs(b)))
    range <- rank_range(groups, x, k, a, b, tol)
    perm_low  <- range[, 1]
    perm_high <- range[, 2]
  } else {
    both <- count_at_least(groups, x, k, a, b)       # outranked at both ends
    perm_low  <- both
    perm_high <- count_at_least(groups, x, k, a) +   # outranked at either end
                 count_at_least(groups, x, k, b) - both
  }

  # The observed line is flat and every other line rises with theta, so the
  # observed count only grows: smallest at a, largest at b.
  obs_a <- 1 + count_at_least(groups, lines$obs[i], 0, a)
  obs_b <- 1 + count_at_least(groups, lines$obs[i], 0, b)

  list(perm_low  = perm_low / (reps + 1),
       perm_high = perm_high / (reps + 1),
       obs_low   = obs_a / (reps + 1),
       obs_high  = obs_b / (reps + 1))
}


# Combining functions applied to a matrix of partial p-values, one labelling
# per row. Larger means more evidence against the null, as in fisher(),
# tippett() and liptak(). Rounding makes equal combinations compare as equal.
combine_rows <- function(p, combn){
  if(is.function(combn)) return(apply(p, 1, combn))
  value <- switch(combn,
                  tippett = 1 - row_min(p),
                  fisher  = -2 * rowSums(log(p)),
                  liptak  = rowSums(stats::qnorm(1 - p)),
                  stop("combn must be 'tippett', 'fisher', 'liptak' or a function"))
  round(value, 9)
}


# Smallest entry of each row
row_min <- function(p){
  smallest <- p[, 1]
  for(i in seq_len(ncol(p))[-1]) smallest <- pmin(smallest, p[, i])
  smallest
}


#' NPC p-value for a constant shift, from precomputed lines
#'
#' Gives the same test as [npc()] with `alternative = "greater"` and the same
#' relabellings, at a fraction of the cost.
#'
#' @param lines Output of [shift_lines()]
#' @param shift One shift value per outcome
#' @param combn 'tippett', 'fisher', 'liptak', or a function of a vector of
#'   p-values that does not decrease when any p-value decreases
#' @return The omnibus p-value
#' @export
npc_shift_p <- function(lines, shift, combn = "tippett"){
  npc_box_p(lines, lower = shift, upper = shift, combn = combn)[["p_low"]]
}


#' Bounds on the NPC p-value over a box of shifts
#'
#' @param lines Output of [shift_lines()]
#' @param lower,upper Corners of the box, one value per outcome
#' @param combn Combining function, as in [npc_shift_p()]
#' @param cache Optional environment in which per-outcome interval bounds are
#'   kept, so boxes that share a side do not recompute it
#' @return `c(p_low, p_high)`: the omnibus p-value is between these for every
#'   shift in the box
#' @export
npc_box_p <- function(lines, lower, upper, combn = "tippett", cache = NULL){
  if(!is.null(lines$strata)) return(strata_box_p(lines, lower, upper, combn, cache))
  d <- length(lower)
  reps <- length(lines$moved)
  perm_low <- perm_high <- matrix(NA_real_, reps, d)
  obs_low <- obs_high <- matrix(NA_real_, 1, d)

  for(i in seq_len(d)){
    key <- sprintf("%d %.17g %.17g", i, lower[i], upper[i])
    bounds <- if(is.null(cache)) NULL else cache[[key]]
    if(is.null(bounds)){
      bounds <- partial_p_bounds(lines, i, lower[i], upper[i])
      if(!is.null(cache)) cache[[key]] <- bounds
    }
    perm_low[, i]  <- bounds$perm_low
    perm_high[, i] <- bounds$perm_high
    obs_low[i]     <- bounds$obs_low
    obs_high[i]    <- bounds$obs_high
  }

  omnibus_bounds(perm_low, perm_high, obs_low, obs_high, combn)
}


# Last step of every p-value bound. The combining function is monotone in
# each partial p-value, so it carries the bounds through. A relabelling
# certainly counts against the observed labelling if its weakest combination
# still matches the observed labelling's strongest; it possibly counts if its
# strongest matches the observed labelling's weakest.
omnibus_bounds <- function(perm_low, perm_high, obs_low, obs_high, combn){
  reps <- nrow(perm_low)
  certain  <- sum(combine_rows(perm_high, combn) >= combine_rows(obs_low, combn))
  possible <- sum(combine_rows(perm_low, combn) >= combine_rows(obs_high, combn))
  c(p_low = (certain + 1) / (reps + 1), p_high = (possible + 1) / (reps + 1))
}


#' Confidence set for a constant shift, as a list of certified boxes
#'
#' Starting from one box of shift values, each box is labelled "in" (every
#' shift in it has NPC p-value above alpha), "out" (none has) or, if the
#' bounds of [npc_box_p()] cannot tell, cut in half along every outcome and
#' tried again. Boxes still unresolved after `max_depth` cuts are returned
#' as "undecided". The 1 - alpha confidence set contains every "in" box and
#' is contained in the "in" and "undecided" boxes together.
#'
#' @param lines Output of [shift_lines()]
#' @param lower,upper Corners of the starting box, one value per outcome
#' @param alpha Significance level
#' @param combn Combining function, as in [npc_shift_p()]
#' @param max_depth Number of times a box may be halved
#' @param inner_corner Optional. A corner above which every shift is known to
#'   be in the set, such as `tippett_band()$inner` for Tippett. Boxes lying
#'   above it are labelled "in" without any computation.
#' @return A data frame with one row per box: `lower_i` and `upper_i` for
#'   each outcome, `status`, `p_low`, `p_high` and `depth`
#' @export
#' @examples
#' set.seed(1)
#' data <- data.frame(group = rep(1:2, each = 10),
#'                    y1 = rnorm(20) + rep(c(1, 0), each = 10),
#'                    y2 = rnorm(20) + rep(c(1, 0), each = 10))
#' perm_set <- relabel_set(data, "group", reps = 199)
#' lines <- shift_lines(data, "group", c("y1", "y2"), perm_set)
#' boxes <- npc_box_set(lines, lower = c(-2, -2), upper = c(2, 2), max_depth = 4)
#' table(boxes$status)
npc_box_set <- function(lines, lower, upper, alpha = 0.05, combn = "tippett",
                        max_depth = 6, inner_corner = NULL){
  d <- length(lower)
  cache <- new.env()
  to_do <- list(list(lower = lower, upper = upper, depth = 0))
  done <- list()            # one numeric row per finished box
  done_status <- character()

  while(length(to_do) > 0){
    box <- to_do[[length(to_do)]]
    to_do[[length(to_do)]] <- NULL

    if(!is.null(inner_corner) && all(box$lower >= inner_corner)){
      p <- c(p_low = NA, p_high = NA)
      status <- "in"
    } else {
      p <- npc_box_p(lines, box$lower, box$upper, combn, cache)
      status <- if(p[["p_low"]] > alpha) "in" else
                if(p[["p_high"]] <= alpha) "out" else "undecided"
    }

    if(status == "undecided" && box$depth < max_depth){
      middle <- (box$lower + box$upper) / 2
      for(corner in 0:(2^d - 1)){
        upper_half <- bitwAnd(corner, 2^(seq_len(d) - 1)) > 0
        to_do[[length(to_do) + 1]] <- list(
          lower = ifelse(upper_half, middle, box$lower),
          upper = ifelse(upper_half, box$upper, middle),
          depth = box$depth + 1)
      }
    } else {
      done[[length(done) + 1]] <- c(box$lower, box$upper, p[["p_low"]], p[["p_high"]], box$depth)
      done_status[length(done)] <- status
    }
  }

  # One data frame at the end: building one per box was most of the run time
  done <- do.call(rbind, done)
  sides <- seq_len(2 * d)
  boxes <- data.frame(done[, sides, drop = FALSE], status = done_status,
                      done[, -sides, drop = FALSE])
  names(boxes) <- c(paste0("lower_", seq_len(d)), paste0("upper_", seq_len(d)),
                    "status", "p_low", "p_high", "depth")
  boxes
}


#' One-sided lower confidence bound for the shift on each outcome
#'
#' The smallest shift at which each outcome's own permutation p-value
#' (alternative "greater") exceeds `level`. With `level = alpha / d` the
#' bounds are the corner of the Bonferroni rectangle.
#'
#' @param lines Output of [shift_lines()]
#' @param level Level of each one-outcome test
#' @return One lower bound per outcome (-Inf if the test never rejects)
#' @export
shift_lower_bound <- function(lines, level = 0.05){
  reps <- length(lines$moved)
  moves <- lines$moved > 0
  # Relabellings that move nobody equal the observed labelling and always
  # count. The others start counting once theta reaches their crossing point.
  always <- 1 + sum(!moves)
  needed <- floor(level * (reps + 1)) + 1 - always
  sapply(seq_along(lines$obs), function(i){
    if(needed <= 0) return(-Inf)
    crossing <- (lines$obs[i] - lines$sums[moves, i]) / lines$moved[moves]
    sort(crossing)[needed]
  })
}


#' Rectangles that sandwich the Tippett confidence set
#'
#' With m the smallest of the observed partial p-values at a shift and N the
#' number of relabellings, the Tippett omnibus p-value of [npc()] satisfies
#' m <= p <= d * m + 1 / (N + 1). So every shift above `inner` (each partial
#' p-value above alpha) is in the set, and every shift in the set is above
#' `outer`, the Bonferroni corner at the slightly reduced level
#' (alpha - 1 / (N + 1)) / d. Only the band between the two needs boxes.
#'
#' @param lines Output of [shift_lines()]
#' @param alpha Significance level
#' @return A list with the corners `outer` and `inner`, one value per outcome
#' @export
tippett_band <- function(lines, alpha = 0.05){
  reps <- length(lines$moved)
  d <- length(lines$obs)
  list(outer = shift_lower_bound(lines, (alpha - 1 / (reps + 1)) / d),
       inner = shift_lower_bound(lines, alpha))
}


#' Lower end of the confidence set on one outcome
#'
#' Finds the smallest shift on one outcome that the set allows, searching
#' over the other outcomes, without mapping the whole set. Boxes are examined
#' lowest first on the chosen outcome: a box that is "out" is dropped, a box
#' that cannot be decided is cut in half along its relatively widest side,
#' and the first box that is "in" ends the search, because every box still
#' waiting starts at least as high.
#'
#' @param lines Output of [shift_lines()]
#' @param outcome Which outcome (its position) to find the lower end for
#' @param lower,upper Corners of the box of shifts to search
#' @param alpha Significance level
#' @param combn Combining function, as in [npc_shift_p()]
#' @param max_depth Number of times each side of a box may be halved
#' @param max_boxes Give up after examining this many boxes
#' @return `c(low, high, boxes)`: the lower end of the set within the search
#'   box is between `low` and `high`; `boxes` is the number examined. `high`
#'   is NA if no "in" box was reached, `low` is NA if the search gave up.
#' @export
npc_lower_end <- function(lines, outcome, lower, upper, alpha = 0.05,
                          combn = "tippett", max_depth = 8, max_boxes = 20000){
  d <- length(lower)
  cache <- new.env()
  smallest_side <- (upper - lower) / 2^max_depth
  waiting <- list(list(lower = lower, upper = upper))
  starts <- lower[outcome]   # where each waiting box starts on the chosen outcome
  undecided_low <- NA        # lowest start among boxes too small to cut again
  examined <- 0

  while(length(waiting) > 0 && examined < max_boxes){
    first <- which.min(starts)
    box <- waiting[[first]]
    waiting[[first]] <- NULL
    starts <- starts[-first]
    examined <- examined + 1

    p <- npc_box_p(lines, box$lower, box$upper, combn, cache)
    if(p[["p_high"]] <= alpha) next                       # out: drop it
    if(p[["p_low"]] > alpha){                             # in: search is over
      low <- min(undecided_low, box$lower[outcome], na.rm = TRUE)
      return(c(low = low, high = box$lower[outcome], boxes = examined))
    }

    sides <- (box$upper - box$lower) / smallest_side      # in units of the smallest side
    if(max(sides) <= 1){
      undecided_low <- min(undecided_low, box$lower[outcome], na.rm = TRUE)
      next
    }
    cut <- which.max(sides)
    middle <- (box$lower[cut] + box$upper[cut]) / 2
    lower_half <- upper_half <- box
    lower_half$upper[cut] <- middle
    upper_half$lower[cut] <- middle
    waiting <- c(waiting, list(lower_half, upper_half))
    starts <- c(starts, lower_half$lower[outcome], upper_half$lower[outcome])
  }

  gave_up <- length(waiting) > 0
  c(low = if(gave_up) NA else undecided_low, high = NA, boxes = examined)
}


#' Label the box algorithm gives to one shift
#'
#' Runs [npc_box_set()] only along the boxes that contain `point`: the
#' starting box is labelled, and while it is "undecided" it is halved along
#' every outcome and the half holding the point is kept. The result is the
#' status the full box set would give the box that holds the point, at a
#' fraction of the cost, so it also works for many outcomes.
#'
#' @param lines Output of [shift_lines()]
#' @param point The shift to look up, one value per outcome
#' @param lower,upper Corners of the starting box; it must contain `point`
#' @param alpha Significance level
#' @param combn Combining function, as in [npc_shift_p()]
#' @param max_depth Number of times a box may be halved
#' @return "in", "out" or "undecided"
#' @export
npc_box_label <- function(lines, point, lower, upper, alpha = 0.05,
                          combn = "tippett", max_depth = 6){
  stopifnot(all(lower <= point), all(point < upper))
  for(depth in 0:max_depth){
    p <- npc_box_p(lines, lower, upper, combn)
    if(p[["p_low"]] > alpha) return("in")
    if(p[["p_high"]] <= alpha) return("out")
    middle <- (lower + upper) / 2
    upper_half <- point >= middle
    lower <- ifelse(upper_half, middle, lower)
    upper <- ifelse(upper_half, upper, middle)
  }
  "undecided"
}


# ---------------------------------------------------------------------------
# Stratified (blocked) designs, combined in two stages as in Pesarin and
# Salmaso, "Permutation Tests for Complex Data" (multi-phase NPC):
#   within each stratum, one partial test per outcome;
#   stage 1: for each outcome, combine its partial p-values across strata and
#            rank the result among the relabellings to get one p-value;
#   stage 2: combine those p-values across outcomes.
# Each outcome has one shift, common to all strata. Labels are permuted within
# strata, so each stratum's statistics are lines in the shift exactly as in
# the unstratified case.


#' Lines for a stratified design, one set per stratum
#'
#' The result can be used wherever the output of [shift_lines()] is used by
#' [npc_shift_p()], [npc_box_p()], [npc_box_set()] and [npc_box_label()];
#' they then compute the two-stage (within strata, then across outcomes) test.
#'
#' @param df,group_col,outcome_cols,treatment_value As in [shift_lines()]
#' @param strata_col The name of the column in df that holds the stratum
#' @param perm_set Matrix of relabellings made within strata, one per row
#'   (see [relabel_set()])
#' @return A list with element `strata`: the output of [shift_lines()] for
#'   each stratum
#' @export
strata_lines <- function(df, group_col, outcome_cols, strata_col, perm_set,
                         treatment_value = unique(df[[group_col]])[1]){
  units_by_stratum <- split(seq_len(nrow(df)), df[[strata_col]])
  list(strata = lapply(units_by_stratum, function(units)
    shift_lines(df[units, ], group_col, outcome_cols, perm_set[, units, drop = FALSE],
                treatment_value)))
}


# For each threshold: how many of `values` are at least as large
count_reaching <- function(values, thresholds)
  length(values) - findInterval(thresholds, sort(values), left.open = TRUE)


# Stage 1 for one outcome: bounds, over theta in [a, b], on the p-value of
# the across-strata combination, for each relabelling and for the observed
# labelling. Same counting rule as npc().
stage_one_bounds <- function(lines, i, a, b, combn){
  by_stratum <- lapply(lines$strata, partial_p_bounds, i = i, a = a, b = b)
  gather <- function(name) do.call(cbind, lapply(by_stratum, `[[`, name))
  reps <- nrow(gather("perm_low"))

  # Combined statistic of each labelling: weakest and strongest it can be
  perm_weak   <- combine_rows(gather("perm_high"), combn)
  perm_strong <- combine_rows(gather("perm_low"), combn)
  obs_weak    <- combine_rows(gather("obs_high"), combn)
  obs_strong  <- combine_rows(gather("obs_low"), combn)

  # Its rank among the relabellings (a relabelling always counts itself)
  list(perm_low  = pmax(1, count_reaching(perm_weak, perm_strong)) / (reps + 1),
       perm_high = count_reaching(perm_strong, perm_weak) / (reps + 1),
       obs_low   = (1 + count_reaching(perm_weak, obs_strong)) / (reps + 1),
       obs_high  = (1 + count_reaching(perm_strong, obs_weak)) / (reps + 1))
}


# Two-stage version of npc_box_p(). Stage-one bounds depend only on one
# outcome's interval, so they are kept in `cache` and reused across boxes.
strata_box_p <- function(lines, lower, upper, combn, cache = NULL){
  bounds <- lapply(seq_along(lower), function(i){
    key <- sprintf("%d %.17g %.17g", i, lower[i], upper[i])
    found <- if(is.null(cache)) NULL else cache[[key]]
    if(is.null(found)){
      found <- stage_one_bounds(lines, i, lower[i], upper[i], combn)
      if(!is.null(cache)) cache[[key]] <- found
    }
    found
  })
  gather <- function(name) do.call(cbind, lapply(bounds, `[[`, name))
  omnibus_bounds(gather("perm_low"), gather("perm_high"),
                 gather("obs_low"), gather("obs_high"), combn)
}


#' Observed p-value of each outcome on its own, at a shift
#'
#' For the output of [shift_lines()] these are the partial p-values; for
#' [strata_lines()] they are the stage-one p-values (each outcome's partial
#' tests combined across strata). Comparing them with alpha / d gives the
#' Bonferroni test of the same shift.
#'
#' @param lines Output of [shift_lines()] or [strata_lines()]
#' @param shift One shift value per outcome
#' @param combn Combining function across strata (ignored without strata)
#' @return One p-value per outcome
#' @export
npc_partial_p <- function(lines, shift, combn = "tippett"){
  sapply(seq_along(shift), function(i)
    if(is.null(lines$strata)) partial_p_bounds(lines, i, shift[i], shift[i])$obs_low
    else stage_one_bounds(lines, i, shift[i], shift[i], combn)$obs_low)
}
