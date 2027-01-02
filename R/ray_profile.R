# Exact NPC p-value along a line of shifts (a "ray"), textbook counting rule.
#
# A ray is the set of shifts start + t * direction, direction >= 0. On
# outcome i the statistic of relabelling j is the line (box_set.R)
#
#     T_ji(t) = x_ji + (start_i + t * direction_i) * k_j,
#
# affine in t with slope direction_i * k_j >= 0; the observed labelling is
# flat. Two lines of one outcome with different k meet once. All counts
# #{l : T_li >= T_ji} are constant between meetings, so for any combining
# function the p-value is a step function of t: constant on the open
# intervals between consecutive meeting times.
#
# What happens at a meeting of a shallower line a and a steeper line b:
# before it a is higher and counts for b; AT it each counts for the other;
# after it only b counts for a. So a meeting is two steps:
#     at t:          count of a goes up   ("b arrives above a")
#     just after t:  count of b goes down ("a leaves from above b").
# The sweep lists the meetings in a window of t, sorts them, and applies
# these steps in order, updating only the labellings whose counts change.
# Labellings with the same k and x on an outcome are one line there, so
# tied (integer) data cost one meeting per pair of distinct lines.
#
# Since the observed line is the shallowest, its counts are the same at a
# meeting and just after it, while the others' can only drop: the p-value
# at a meeting time is never above the p-value just after it.


#' Exact NPC p-value along a ray of shifts
#'
#' The p-value of [npc_shift_p()] at the shifts `start + t * direction` is a
#' step function of t. This function finds every step in a window of t by
#' sweeping over the points where the statistics of two labellings meet.
#' It works in any number of outcomes and needs no boxes.
#'
#' The sum of the outcomes as a statistic, alone or next to the outcomes,
#' is available through [add_sum_line()].
#'
#' Meeting times closer together than `tol` are treated as one point. With
#' non-integer data a meeting time is usually not a machine number, so
#' [npc_shift_p()] evaluated "at" it returns the value of a neighbouring
#' piece; the value in `at` is the one with the tie.
#'
#' @param lines Output of [shift_lines()]
#' @param start Shift at t = 0, one value per outcome
#' @param direction Direction of the ray, one value per outcome; none
#'   negative, at least one positive
#' @param combn Combining function, as in [npc_shift_p()]. 'tippett',
#'   'fisher' and 'liptak' use compiled code; a function is slower.
#' @param rule Counting rule; only "textbook" is available
#' @param window `c(from, to)`: the values of t to cover. Default `NULL` is
#'   the whole ray, which can have up to d (N + 1)^2 / 2 meetings.
#' @param tol Meeting times this close are one point; default 1e-12 times
#'   the size of the window
#' @param max_meetings Stop if the window holds more meetings than this
#' @return A list of class `ray_profile`:
#'   * `window`;
#'   * `breaks`: the values of t in the window, in increasing order, at or
#'     just after which the p-value changes;
#'   * `at`: the p-value at each break;
#'   * `pieces`: the p-value on the open intervals between breaks, one more
#'     than `breaks`: `pieces[1]` is for `window[1] < t < breaks[1]` and
#'     `pieces[i + 1]` for t between `breaks[i]` and `breaks[i + 1]` (or
#'     the end of the window);
#'   * `p_from`: the p-value at `window[1]` itself (`NA` for the whole ray);
#'   * `meetings`: the number of meetings of distinct lines swept;
#'   * `start`, `direction`.
#'
#'   Read it at any t with [ray_p()].
#' @export
#' @examples
#' set.seed(1)
#' data <- data.frame(group = rep(1:2, each = 10),
#'                    y1 = rnorm(20) + rep(c(1, 0), each = 10),
#'                    y2 = rnorm(20) + rep(c(1, 0), each = 10))
#' perm_set <- relabel_set(data, "group", reps = 199)
#' lines <- shift_lines(data, "group", c("y1", "y2"), perm_set)
#' profile <- ray_profile(lines, start = c(0, 0), direction = c(1, 1), window = c(-1, 1))
#' ray_p(profile, c(-0.5, 0, 0.5))
#' npc_shift_p(lines, c(0.5, 0.5))
#' ray_lower_bound(lines, c(0, 0), c(1, 1), alpha = 0.05)
ray_profile <- function(lines, start, direction, combn = "tippett", rule = "textbook",
                        window = NULL, tol = NULL, max_meetings = 5e6){
  check_ray(lines, start, direction, rule)
  if(is.null(window)) window <- c(-Inf, Inf)
  stopifnot(length(window) == 2, window[1] < window[2])
  if(ray_setup(lines, start, direction, window, count_only = TRUE) > max_meetings)
    stop("more than max_meetings meetings in the window: give a narrower `window`")
  setup <- ray_setup(lines, start, direction, window)

  # Meetings in order of time; those at the same time (within tol) are one group
  if(is.null(tol)){
    ends <- window[is.finite(window)]
    tol <- 1e-12 * max(abs(ends), if(length(ends) == 2) diff(ends), 0)
  }
  order_t <- order(setup$t)
  t <- setup$t[order_t]
  new_group <- c(TRUE, diff(t) > tol)[seq_along(t)]
  group_end <- if(length(t)) c(which(new_group)[-1] - 1L, length(t)) else integer(0)

  reach <- ray_sweep(setup$count, setup$outcome[order_t], setup$shallow[order_t],
                     setup$steep[order_t], group_end, setup$line_start, setup$line_rows,
                     setup$size, combn)
  labellings <- nrow(setup$count)
  groups <- length(group_end)
  before <- reach[1] / labellings                            # on the piece before each group
  at <- reach[1 + seq_len(groups)] / labellings
  after <- reach[1 + groups + seq_len(groups)] / labellings
  changes <- at != c(before, after)[seq_len(groups)] | after != c(before, after)[seq_len(groups)]

  structure(list(window = window, breaks = t[new_group][changes], at = at[changes],
                 pieces = c(before, after[changes]),
                 p_from = if(is.finite(window[1])) npc_shift_p(lines, start + window[1] * direction, combn) else NA,
                 meetings = length(t), start = start, direction = direction),
            class = "ray_profile")
}


#' Read a ray profile at given points
#'
#' @param profile Output of [ray_profile()]
#' @param t Points on the ray (the shift is `start + t * direction`)
#' @return The NPC p-value at each t; `NA` outside the profile's window
#' @export
ray_p <- function(profile, t){
  piece <- findInterval(t, profile$breaks)                   # breaks at or before t
  p <- profile$pieces[piece + 1]
  on_break <- piece > 0 & t == c(NA, profile$breaks)[piece + 1]
  p[on_break] <- profile$at[piece[on_break]]
  p[t == profile$window[1]] <- profile$p_from
  p[t < profile$window[1] | t > profile$window[2]] <- NA
  p
}


#' Lower confidence bound along a ray: the first accepted point
#'
#' Returns L = the smallest t such that shifts `start + t * direction` with
#' t just above it (or t itself) have NPC p-value above alpha: every
#' smaller t is rejected. For a ray fixed before seeing the data this is a
#' valid 1 - alpha bound: with probability at least 1 - alpha the true
#' shift is not at or below `start + t * direction` for any t < L. Without
#' assuming a constant shift, the same holds for the vector of largest
#' individual effects, one per outcome (the test is valid whenever every
#' unit's effect on every outcome is at most the hypothesised shift).
#'
#' **Warning.** For two or more outcomes the p-value is not monotone along
#' a ray, so the set of accepted t can have gaps. The largest rejected t is
#' *not* a valid bound: there are designs where "largest rejected point
#' above the truth" happens with probability above alpha. Only the first
#' accepted point is reported. Nor does the bound hold for a ray chosen
#' after seeing the data.
#'
#' The search starts where rejection is certain: with d outcomes, the
#' p-value is at most alpha while every outcome's own p-value is at most
#' alpha / d (for Tippett, while any is). It then sweeps upwards with
#' [ray_profile()] until the first accepted point. A function as `combn`
#' has no such starting point and is swept from the far end of the ray.
#' With many labellings and untied data the ray can hold tens of millions
#' of meetings; see `max_meetings`.
#'
#' @param lines Output of [shift_lines()]
#' @param start,direction The ray, as in [ray_profile()]
#' @param alpha Significance level
#' @param combn Combining function, as in [npc_shift_p()]
#' @param max_meetings Most meetings swept at a time. A longer stretch of
#'   the ray is first tried with the certified bounds of [npc_box_p()]
#'   (which can show that all of it is rejected) and otherwise halved.
#' @return A list: `bound` (L; `-Inf` if no t is rejected, `Inf` if none is
#'   accepted), `attained` (is the p-value at L itself above alpha?),
#'   `p` (the p-value just above L) and `meetings` (swept in all)
#' @export
ray_lower_bound <- function(lines, start, direction, alpha = 0.05, combn = "tippett",
                            max_meetings = 5e5){
  check_ray(lines, start, direction, "textbook")
  d <- length(start)
  moving <- direction > 0
  x <- rbind(lines$obs, lines$sums)

  # Where on the ray every outcome (all = TRUE) or the first outcome
  # (all = FALSE) has reached its own lower bound at the given level
  position <- function(level, all){
    bound <- shift_lower_bound(lines, level)
    at <- ifelse(moving, (bound - start) / direction, ifelse(start >= bound, -Inf, Inf))
    if(all) max(at) else min(at)
  }
  # Every t below `from` is rejected; every t from `to` on has the same verdict
  spread <- apply(x[, moving, drop = FALSE], 2, function(column) diff(range(column)))
  first_meeting <- min((-spread - start[moving]) / direction[moving])
  last_meeting  <- max((spread - start[moving]) / direction[moving])
  from <- if(is.function(combn)) -Inf else position(alpha / d, all = identical(combn, "tippett"))
  to <- last_meeting
  if(identical(combn, "tippett")) to <- min(to, position(alpha, all = TRUE))
  to <- to + 1e-9 * max(1, abs(to))                          # so that rounding cannot drop the last meeting
  if(from == Inf) return(list(bound = Inf, attained = FALSE, p = NA, meetings = 0))
  certified <- from > -Inf
  if(!certified) from <- first_meeting - 1                   # the p-value is constant below this

  p_from <- npc_shift_p(lines, start + from * direction, combn)
  if(p_from > alpha)
    return(list(bound = if(certified) from else -Inf, attained = certified, p = p_from, meetings = 0))

  meetings <- 0
  # The first accepted point in (from, to], or NULL if all of it is rejected.
  # A stretch with more than max_meetings meetings is first tried with the
  # certified bound of npc_box_p() on the box it spans (p_high <= alpha: all
  # rejected), and otherwise halved, left half first.
  search <- function(from, to){
    if(ray_setup(lines, start, direction, c(from, to), count_only = TRUE) > max_meetings){
      corners <- npc_box_p(lines, start + from * direction, start + to * direction, combn)
      if(corners[["p_high"]] <= alpha) return(NULL)
      middle <- (from + to) / 2
      if(middle <= from || middle >= to) stop("too many meetings at one point: raise max_meetings")
      found <- search(from, middle)
      return(if(is.null(found)) search(middle, to) else found)
    }
    profile <- ray_profile(lines, start, direction, combn, window = c(from, to),
                           max_meetings = max_meetings)
    meetings <<- meetings + profile$meetings
    # first accepted piece or break, in the order piece 1, break 1, piece 2, ...
    piece <- match(TRUE, profile$pieces > alpha)
    point <- match(TRUE, profile$at > alpha)
    if(!is.na(point) && (is.na(piece) || point < piece))
      return(list(bound = profile$breaks[point], attained = TRUE, p = profile$pieces[point + 1]))
    if(!is.na(piece))
      return(list(bound = c(from, profile$breaks)[piece], attained = FALSE, p = profile$pieces[piece]))
    NULL
  }
  found <- if(from < to) search(from, to)
  if(is.null(found)) found <- list(bound = Inf, attained = FALSE, p = NA)
  c(found, meetings = meetings)
}


#' Add a weighted sum of the outcomes as one more outcome
#'
#' The statistic `sum(weights * T_i)` is the treated sum of the composite
#' outcome `sum(weights * y_i)`, a line in the single number
#' `sum(weights * shift)`. Appending it to `lines` makes the sum available
#' to every function that takes `lines`: with `combn = "tippett"` the test
#' is "Tippett plus sum"; with `only = TRUE` the result has the composite
#' alone, the one-outcome test of `sum(weights * shift)`.
#'
#' The shift of the new outcome must be consistent with the others: pass
#' `c(shift, sum(weights * shift))` (and for a ray the same for `start`
#' and `direction`), or just `sum(weights * shift)` with `only = TRUE`.
#'
#' Use whole-number weights on integer data: with weights such as 1/d the
#' sums are inexact in floating point and ties can be missed.
#'
#' @param lines Output of [shift_lines()]
#' @param weights One weight per outcome
#' @param only If `TRUE`, return the composite outcome alone
#' @return `lines` with one more outcome (or with that outcome only)
#' @export
add_sum_line <- function(lines, weights = rep(1, length(lines$obs)), only = FALSE){
  if(!is.null(lines$strata)) stop("add_sum_line() needs shift_lines() output, not strata_lines()")
  stopifnot(length(weights) == length(lines$obs))
  obs <- sum(weights * lines$obs)
  sums <- as.vector(lines$sums %*% weights)
  sums[lines$moved == 0] <- obs                    # the observed labelling again: tied bit for bit
  out <- list(obs = c(if(!only) lines$obs, obs), sums = cbind(if(!only) lines$sums, sums, deparse.level = 0),
              moved = lines$moved)
  out$groups <- c(if(!only) lines$groups, list(slope_groups(sums, lines$moved)))
  out$pool <- c(if(!only) lines$pool, list(slope_groups(c(obs, sums), c(0, lines$moved))))
  if(!only && is.null(lines$groups)) out$groups <- out$pool <- NULL
  out
}


# Argument checks shared by ray_profile() and ray_lower_bound()
check_ray <- function(lines, start, direction, rule){
  if(!is.null(lines$strata)) stop("rays need shift_lines() output, not strata_lines()")
  if(!identical(rule, "textbook")) stop("ray profiles are implemented for rule = \"textbook\" only")
  stopifnot(length(start) == length(lines$obs), length(direction) == length(start),
            is.finite(start), is.finite(direction))
  if(any(direction < 0) || all(direction == 0))
    stop("`direction` must have no negative entry and at least one positive entry")
}


# Everything the sweep needs for the window (from, to] of t:
#   count     labellings x outcomes: #{l : T_l >= T_j} just after `from`
#             (row 1 is the observed labelling)
#   t, outcome, shallow, steep   one entry per meeting of two distinct lines
#             in the window; lines are numbered across outcomes
#   line_rows, line_start   the labellings on line l are
#             line_rows[(line_start[l] + 1):line_start[l + 1]]
#   size      number of labellings on each line
# With count_only = TRUE, just the number of meetings.
ray_setup <- function(lines, start, direction, window, count_only = FALSE){
  k <- c(0, lines$moved)
  labellings <- length(k)
  d <- length(start)
  count <- matrix(0L, labellings, d)
  meetings <- 0
  events <- list()
  line_rows <- list()
  size <- list()
  lines_before <- 0L                                         # lines of earlier outcomes

  for(i in seq_len(d)){
    x <- c(lines$obs[i], lines$sums[, i])
    if(direction[i] == 0){
      # This outcome does not move: its counts are those at the one shift
      if(!count_only) count[, i] <- as.integer(count_at_least(outcome_pool(lines, i), x, k, start[i]))
      next
    }
    shift_from <- start[i] + window[1] * direction[i]
    shift_to   <- start[i] + window[2] * direction[i]

    # Distinct lines, sorted by slope and then intercept
    sorted <- order(k, x)
    fresh <- c(TRUE, diff(k[sorted]) != 0 | diff(x[sorted]) != 0)
    line <- cumsum(fresh)                                    # line of each sorted labelling
    line_k <- k[sorted][fresh]
    line_x <- x[sorted][fresh]
    line_size <- tabulate(line)
    slopes <- unique(line_k)
    members <- split(seq_along(line_k), match(line_k, slopes))   # lines of each slope
    # labellings on the lines of a slope group from position m + 1 on
    above <- lapply(members, function(m) c(rev(cumsum(rev(line_size[m]))), 0))

    # Same slope: a line counts the lines of its slope at or above it
    line_count <- numeric(length(line_k))
    for(g in seq_along(slopes)) line_count[members[[g]]] <- above[[g]][seq_along(members[[g]])]

    for(g in seq_along(slopes)) for(h in seq_along(slopes)[-seq_len(g)]){
      a <- members[[g]]                                      # shallower lines
      b <- members[[h]]                                      # steeper lines
      gap <- slopes[g] - slopes[h]                           # < 0
      # Lines a and b meet at the shift (x_a - x_b) / (-gap). In terms of
      # the intercepts: after `from` iff x_b < x_a + shift_from * gap, and
      # by `to` iff x_b >= x_a + shift_to * gap. Both sides of every count
      # below use these same two comparisons.
      height_from <- line_x[a] + shift_from * gap
      height_to   <- line_x[a] + shift_to * gap
      passed <- findInterval(line_x[b], height_from)         # for each b: lines a already passed
      reached <- findInterval(line_x[b], height_to)          # ... and passed by the end
      meetings <- meetings + sum(reached - passed)
      if(count_only) next
      # Just after `from`: b counts the a's it has not passed; a counts the b's that passed it
      line_count[b] <- line_count[b] + above[[g]][passed + 1]
      line_count[a] <- line_count[a] +
        above[[h]][findInterval(height_from, line_x[b], left.open = TRUE) + 1]
      if(any(reached > passed)){
        shallow <- a[sequence(reached - passed, from = passed + 1)]
        steep <- rep(b, reached - passed)
        t <- ((line_x[shallow] - line_x[steep]) / (-gap) - start[i]) / direction[i]
        events[[length(events) + 1]] <- list(
          t = pmin(pmax(t, window[1]), window[2]),           # rounding must not leave the window
          outcome = rep(i, length(t)), shallow = lines_before + shallow, steep = lines_before + steep)
      }
    }
    if(count_only) next
    count[sorted, i] <- as.integer(line_count[line])
    line_rows[[i]] <- sorted                                 # labellings in line order
    size[[i]] <- line_size
    lines_before <- lines_before + length(line_k)
  }
  if(count_only) return(meetings)

  gather <- function(name) unlist(lapply(events, `[[`, name))
  size <- as.integer(unlist(size))
  list(count = count, t = as.numeric(gather("t")), outcome = as.integer(gather("outcome")),
       shallow = as.integer(gather("shallow")), steep = as.integer(gather("steep")),
       line_rows = as.integer(unlist(line_rows)), line_start = c(0L, cumsum(size)), size = size)
}


# Apply the meetings in order. Returns the number of labellings whose
# combined statistic reaches the observed one: before the first group of
# meetings, then AT each group, then just AFTER each group.
ray_sweep <- function(count, outcome, shallow, steep, group_end, line_start, line_rows, size, combn){
  labellings <- nrow(count)
  if(use_c() && !is.function(combn)){
    p <- seq_len(labellings) / labellings
    score <- switch(combn, tippett = -p, fisher = log(p), liptak = stats::qnorm(1 - p),
                    stop("combn must be 'tippett', 'fisher', 'liptak' or a function"))
    return(.Call(C_ray_sweep, count, outcome, shallow, steep, as.integer(group_end),
                 line_start, line_rows, size, if(combn == "tippett") 1L else 2L,
                 score, if(combn == "fisher") -2 else 1))
  }
  ray_sweep_r(count, outcome, shallow, steep, group_end, line_start, line_rows, size, combn)
}

# The sweep in R: the reference for the compiled version, and the only
# version for a function as `combn`.
ray_sweep_r <- function(count, outcome, shallow, steep, group_end, line_start, line_rows, size, combn){
  labellings <- nrow(count)
  combined <- combine_rows(count / labellings, combn)
  reach <- before <- sum(combined >= combined[1])
  on_line <- function(l) line_rows[seq.int(line_start[l] + 1L, line_start[l + 1L])]

  # New combined statistics of the labellings whose counts changed
  refresh <- function(rows){
    rows <- unique(rows)
    fresh <- combine_rows(count[rows, , drop = FALSE] / labellings, combn)
    if(1L %in% rows && fresh[rows == 1L] != combined[1]){
      combined[rows] <<- fresh                               # the observed statistic moved: recount
      reach <<- sum(combined >= combined[1])
    } else {
      reach <<- reach + sum(fresh >= combined[1]) - sum(combined[rows] >= combined[1])
      combined[rows] <<- fresh
    }
  }

  groups <- length(group_end)
  at <- after <- numeric(groups)
  first <- 1L
  for(g in seq_len(groups)){
    together <- first:group_end[g]
    # at the meeting time: labellings on the shallower line count those on the steeper line
    changed <- integer(0)
    for(e in together){
      rows <- on_line(shallow[e])
      count[rows, outcome[e]] <- count[rows, outcome[e]] + size[steep[e]]
      changed <- c(changed, rows)
    }
    refresh(changed)
    at[g] <- reach
    # just after: labellings on the steeper line stop counting those on the shallower line
    changed <- integer(0)
    for(e in together){
      rows <- on_line(steep[e])
      count[rows, outcome[e]] <- count[rows, outcome[e]] - size[shallow[e]]
      changed <- c(changed, rows)
    }
    refresh(changed)
    after[g] <- reach
    first <- group_end[g] + 1L
  }
  c(before, at, after)
}
