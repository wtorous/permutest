# The exact one-sided Tippett confidence set for a constant shift.
#
# "Exact" means the set {theta : p(theta) > alpha} for the given relabellings,
# with nothing undecided and no starting box. Only for the Tippett combining
# function, alternative "greater", unstratified designs.
#
# COUNTING RULE: the textbook one. The observed labelling and the N
# relabellings are ranked together: on outcome i, the count of a labelling is
# the number of the N + 1 labellings whose statistic is at least as large
# (itself included), and its partial p-value is count / (N + 1). The omnibus
# p-value is the share of the N + 1 labellings whose smallest count is at
# most the observed labelling's smallest count. (npc_shift_p() ranks a
# relabelling among the relabellings only; see exact_p() for this rule.)
#
# Theory in three lines (labellings are lines in theta_i, as in box_set.R):
#   r        = smallest over outcomes of the observed labelling's count,
#   S_i(r)   = labellings whose count on outcome i is at most r,
#   p(theta) = |union over i of S_i(r)| / (N + 1).
# S_i(r) has at most r members, so only lines that are among the top
# `need - 1` on some outcome can matter, where `need` is the smallest number
# of labellings with need / (N + 1) > alpha; and S_i(r) changes only where
# two such lines cross. Each outcome's axis is cut at those crossings into
# faces (the crossing points, and the open intervals between them), and the
# set is a union of products of faces.


# Smallest number of labellings u (of reps + 1) with u / (reps + 1) > alpha
count_needed <- function(reps, alpha) which(seq_len(reps + 1) / (reps + 1) > alpha)[1]


# For each target line (intercept xt, slope st) at shift `at`: how many lines
# are at least as high. `groups` holds the lines' intercepts, sorted, one
# vector per slope in `slopes`. With margin > 0: how many are higher by more
# than the margin.
lines_reaching <- function(groups, slopes, xt, st, at, margin = 0){
  total <- numeric(length(xt))
  for(g in seq_along(groups)){
    threshold <- xt + at * (st - slopes[g]) + margin
    total <- total + length(groups[[g]]) -
      findInterval(threshold, groups[[g]], left.open = margin == 0)
  }
  total
}


# For each target line: how many lines are higher (by more than the margin)
# at every shift between lo and hi; either end may be infinite. A steeper
# line that is higher at lo stays higher; a shallower one must be higher at hi.
lines_above_throughout <- function(groups, slopes, xt, st, lo, hi, margin){
  total <- numeric(length(xt))
  for(g in seq_along(groups)){
    end <- ifelse(slopes[g] > st, lo, hi)
    threshold <- ifelse(slopes[g] == st, xt, xt + (st - slopes[g]) * end) + margin
    total <- total + length(groups[[g]]) - findInterval(threshold, groups[[g]])
  }
  total
}


# One outcome's axis. Line 1 is the observed labelling, line j + 1 is
# relabelling j. The axis starts at breaks[1] and runs to `upper`.
# Faces: face 2b - 1 is the point breaks[b]; face 2b is the open interval
# from breaks[b] to the next break (the last one runs to `upper`).
# Returned:
#   breaks     where two lines that matter cross, in order. breaks[1] is the
#              smallest shift at which the observed count reaches `r_min`
#              (below it every shift is outside the set), or, if there is no
#              such shift, a point below every crossing
#   below_out  TRUE if every shift below breaks[1] is outside the set
#   init       every line's count on face 2, capped at need
#   events     one row per (break, line through a crossing there): the line's
#              count before the break, at it and after it, capped at need
#   r          the observed count on faces 2b - 1 and 2b, capped at need
exact_axis <- function(x, s, need, r_min, upper = Inf, tol = 1e-9){
  n_lines <- length(x)
  x[s == 0] <- x[1]             # a relabelling that moves nobody IS the observed labelling
  tol <- tol * max(1, abs(x))
  slopes <- sort(unique(s))
  groups <- lapply(slopes, function(g) sort(x[s == g]))

  # Where the axis starts: the observed count is the number of flat lines at
  # least as high, plus the rising lines that have reached the observed line
  flat <- sum(x[s == 0] >= x[1])
  reach <- sort((x[1] - x[s > 0]) / s[s > 0])
  if(flat + length(reach) < r_min) return(list(empty = TRUE))   # count never reaches r_min
  lo <- if(flat >= r_min) -Inf else reach[r_min - flat]
  stopifnot(lo < upper)

  # Lines that can ever be among the top need - 1: fewer than that many
  # lines are above them all the way from lo to upper
  top <- which(lines_above_throughout(groups, slopes, x, s, lo, upper, tol) < need - 1)

  # Crossings of two such lines inside [lo, upper), one pair of slopes at a time
  pairs <- list()
  for(a in seq_along(slopes)) for(b in seq_along(slopes)){
    if(b <= a) next
    shallow <- top[s[top] == slopes[a]]
    steep   <- top[s[top] == slopes[b]]
    if(length(shallow) == 0 || length(steep) == 0) next
    cross <- outer(x[shallow], x[steep], "-") / (slopes[b] - slopes[a])
    keep <- which(cross >= lo & cross < upper, arr.ind = TRUE)
    if(nrow(keep) == 0) next
    pairs[[length(pairs) + 1]] <- data.frame(shallow = shallow[keep[, 1]], steep = steep[keep[, 2]],
                                             cross = cross[keep])
  }
  pairs <- if(length(pairs)) do.call(rbind, pairs) else
    data.frame(shallow = integer(0), steep = integer(0), cross = numeric(0))
  # ... a crossing matters only if fewer than need - 1 lines pass above it
  # (otherwise both lines have counts of at least need on both sides of it)
  height <- x[pairs$shallow] + pairs$cross * s[pairs$shallow]
  above <- numeric(nrow(pairs))
  for(part in split(seq_len(nrow(pairs)), ceiling(seq_len(nrow(pairs)) / 1e6)))
    above[part] <- lines_reaching(groups, slopes, height[part], 0, pairs$cross[part], tol)
  pairs <- pairs[above < need - 1, ]

  breaks <- sort(unique(pairs$cross))
  if(!is.finite(lo)) breaks <- c(if(length(breaks)) breaks[1] - 1 else 0, breaks)
  if(length(breaks) == 0) breaks <- lo
  n_breaks <- length(breaks)
  # One shift inside each open face, at which to count
  inside <- (breaks + c(breaks[-1], if(is.finite(upper)) upper else breaks[n_breaks] + 2)) / 2

  # Counts on the first open face, all lines; then, for each line through a
  # crossing, its count just after (counted there) and at the crossing: a line
  # is tied with the lines it meets, so there it also counts the shallower ones
  init <- pmin(lines_reaching(groups, slopes, x, s, inside[1]), need)
  at_break <- match(pairs$cross, breaks)
  key <- function(b, line) (b - 1) * n_lines + line
  events <- data.frame(b = c(at_break, at_break), line = c(pairs$shallow, pairs$steep))
  events <- events[!duplicated(key(events$b, events$line)), ]
  events$after <- pmin(lines_reaching(groups, slopes, x[events$line], s[events$line],
                                      inside[events$b]), need)
  shallower <- tabulate(match(key(at_break, pairs$steep), key(events$b, events$line)), nrow(events))
  events$at <- pmin(events$after + shallower, need)
  # count before the break = count after the line's previous break
  events <- events[order(events$line, events$b), ]
  first <- c(TRUE, events$line[-1] != events$line[-nrow(events)])
  events$before <- c(NA, events$after[-nrow(events)])
  events$before[first] <- init[events$line[first]]
  events$before[events$b == 1] <- NA
  events <- events[order(events$b, events$line), ]
  rownames(events) <- NULL

  # Observed count: it never falls, and at a break it already has its new value
  r <- rep(init[1], n_breaks)
  observed <- events$line == 1
  r[events$b[observed]] <- events$after[observed]
  r <- cummax(r)

  list(empty = FALSE, breaks = breaks, upper = upper, below_out = is.finite(lo),
       init = init, events = events, r = r, need = need,
       n_crossings = nrow(pairs), n_top = length(top), cache = new.env())
}


#' Prepare the exact Tippett confidence set
#'
#' Finds, for each outcome, the shifts at which the Tippett p-value can
#' change from above alpha to below or back: the crossings of two lines that
#' are among the highest few. Everything else about the exact set
#' ([exact_member()], [exact_p()], [exact_lower_end()], [exact_set()],
#' [exact_volume()]) is read off the result.
#'
#' The counting rule is the textbook one: the observed labelling and the
#' relabellings are ranked together. Tippett's combining function,
#' alternative "greater", unstratified designs only.
#'
#' @param lines Output of [shift_lines()]
#' @param alpha Significance level
#' @param upper Optional. Largest shift of interest on each outcome (one value,
#'   or one per outcome). The default covers every shift.
#' @return A list of class "exact_axes": `axes` (one per outcome: `breaks`,
#'   the shifts where something changes, and what changes there), `need` (a
#'   shift is in the set when at least this many of the N + 1 labellings
#'   count), `r_min` (smallest observed count a shift in the set can have on
#'   any outcome), `reps`, `alpha` and `lines`
#' @export
#' @examples
#' set.seed(1)
#' data <- data.frame(group = rep(1:2, each = 10),
#'                    y1 = rnorm(20) + rep(c(1, 0), each = 10),
#'                    y2 = rnorm(20) + rep(c(1, 0), each = 10))
#' perm_set <- relabel_set(data, "group", reps = 199)
#' lines <- shift_lines(data, "group", c("y1", "y2"), perm_set)
#' ax <- exact_axes(lines)
#' exact_member(ax, c(0, 0))
#' exact_lower_end(ax, 1)
#' cells <- exact_set(ax)
#' exact_volume(ax, lower = c(-2, -2), upper = c(2, 2))
exact_axes <- function(lines, alpha = 0.05, upper = Inf){
  stopifnot(is.null(lines$strata))
  d <- length(lines$obs)
  reps <- length(lines$moved)
  need <- count_needed(reps, alpha)
  # the union of d sets of at most r labellings has at most d * r members
  r_min <- ceiling(need / d)
  upper <- rep(upper, length.out = d)
  axes <- lapply(seq_len(d), function(i)
    exact_axis(c(lines$obs[i], lines$sums[, i]), c(0, lines$moved), need, r_min, upper[i]))
  structure(list(axes = axes, need = need, r_min = r_min, reps = reps, alpha = alpha,
                 lines = lines, empty = any(sapply(axes, `[[`, "empty"))),
            class = "exact_axes")
}


# Which face of an axis holds each shift (0: below the axis)
face_of <- function(axis, shift){
  stopifnot(shift < axis$upper)
  b <- findInterval(shift, axis$breaks)
  ifelse(b == 0, 0, ifelse(shift == axis$breaks[pmax(b, 1)], 2 * b - 1, 2 * b))
}


# Observed count (capped at need) on each face
face_r <- function(axis, face) axis$r[(face + 1) %/% 2]


# The sets S(r) = {lines with count at most r} along one axis, as runs of
# consecutive faces with the same set. With open_only, only the open faces
# are looked at (a run then stands for the open intervals in it).
# Returns `first` (first face of each run), `sets` (runs by lines, TRUE for
# members) and `lines` (which line each column is).
level_runs <- function(axis, r, open_only = FALSE){
  name <- paste(r, open_only)
  if(!is.null(axis$cache[[name]])) return(axis$cache[[name]])
  ev <- axis$events
  # a line's membership changes at a break if its count is at most r on one
  # side; its count AT the break is the largest of the three
  later <- ev[ev$b > 1 & pmin(ev$before, ev$after) <= r & ev$at > r, ]
  start <- ev[ev$b == 1 & ev$after <= r & ev$at > r, ]
  lines <- sort(unique(c(which(axis$init <= r), later$line)))
  on_face_2 <- axis$init[lines] <= r

  where <- sort(unique(later$b))
  cell <- cbind(match(later$b, where), match(later$line, lines))
  change <- matrix(0L, length(where) + 1, length(lines))
  change[1, ] <- on_face_2
  change[cbind(cell[, 1] + 1, cell[, 2])] <- (later$after <= r) - (later$before <= r)
  after <- matrix(apply(change, 2, cumsum), nrow(change)) > 0     # row 1: face 2
  if(open_only){
    sets <- after
    first <- c(2, 2 * where)
  } else {
    at <- after
    at[1, match(start$line, lines)] <- FALSE
    at[cbind(cell[, 1] + 1, cell[, 2])] <- FALSE
    rows <- as.vector(rbind(seq_len(nrow(at)), nrow(at) + seq_len(nrow(at))))
    sets <- rbind(at, after)[rows, , drop = FALSE]                # point, interval, point, ...
    first <- as.vector(rbind(c(1, 2 * where - 1), c(2, 2 * where)))
  }
  # join neighbouring runs with the same set
  new <- c(TRUE, rowSums(sets[-1, , drop = FALSE] != sets[-nrow(sets), , drop = FALSE]) > 0)
  runs <- list(first = first[new], sets = sets[new, , drop = FALSE], lines = lines)
  if(length(runs$sets) <= 2e5) axis$cache[[name]] <- runs       # keep small ones for exact_member()
  runs
}


# What one axis can contribute at level r (the smallest observed count):
# either the observed count on this outcome is r ("min": one run, the faces
# where it is r, and the set is the labellings at least as high as the
# observed one), or it is larger (the runs of S(r) on those faces).
# Returns one row per choice: from, to (faces), is_min, and the sets as a
# matrix over the lines in `lines`.
level_choices <- function(axis, r, open_only){
  runs <- level_runs(axis, r, open_only)
  n_faces <- 2 * length(axis$breaks)
  step <- if(open_only) 2 else 1
  last <- c(runs$first[-1] - step, n_faces)
  faces <- if(open_only) seq(2, n_faces, 2) else seq_len(n_faces)
  equal <- faces[face_r(axis, faces) == r]
  larger <- faces[face_r(axis, faces) > r]

  from <- to <- row <- integer(0); is_min <- logical(0)
  if(length(equal) > 0){
    from <- equal[1]; to <- equal[length(equal)]; is_min <- TRUE
    row <- findInterval(from, runs$first)
  }
  if(length(larger) > 0){
    keep <- which(last >= larger[1])
    from <- c(from, pmax(runs$first[keep], larger[1])); to <- c(to, last[keep])
    is_min <- c(is_min, rep(FALSE, length(keep))); row <- c(row, keep)
  }
  list(from = from, to = to, is_min = is_min,
       sets = runs$sets[row, , drop = FALSE], lines = runs$lines)
}


# level_choices() for every axis, with the sets written over one common list
# of lines, and each choice's ends as numbers
all_choices <- function(ax, r, open_only = TRUE){
  choices <- lapply(ax$axes, level_choices, r = r, open_only = open_only)
  lines <- sort(unique(unlist(lapply(choices, `[[`, "lines"))))
  for(i in seq_along(choices)){
    sets <- matrix(FALSE, length(choices[[i]]$from), length(lines))
    sets[, match(choices[[i]]$lines, lines)] <- choices[[i]]$sets
    choices[[i]]$sets <- sets
    limits <- face_limits(ax$axes[[i]], choices[[i]]$from, choices[[i]]$to)
    choices[[i]]$lower <- limits$lower
    choices[[i]]$upper <- limits$upper
  }
  choices
}


# Ends of a run of faces as numbers, and whether each end belongs to it
face_limits <- function(axis, from, to){
  ends <- c(axis$breaks, axis$upper)
  data.frame(lower = axis$breaks[(from + 1) %/% 2], lower_closed = from %% 2 == 1,
             upper = ends[to %/% 2 + 1],            upper_closed = to %% 2 == 1)
}


# Size of the union of `base` with one set from each matrix in `sets`, for
# every combination: an array with one dimension per matrix.
union_sizes <- function(base, sets){
  free <- !base
  if(length(sets) == 0) return(sum(base))
  first <- sets[[1]][, free, drop = FALSE] + 0
  if(length(sets) == 1) return(sum(base) + rowSums(first))
  if(length(sets) == 2){
    second <- sets[[2]][, free, drop = FALSE] + 0
    return(sum(base) + outer(rowSums(first), rowSums(second), "+") - tcrossprod(first, second))
  }
  # more than two: fix the first one, do the rest, stack
  slices <- lapply(seq_len(nrow(first)), function(a) union_sizes(base | sets[[1]][a, ], sets[-1]))
  aperm(array(unlist(slices), c(sapply(sets[-1], nrow), nrow(first))), c(length(sets), seq_len(length(sets) - 1)))
}


# Visit every piece of the region where the smallest observed count is at
# most need - 1. For each level r and each non-empty group of outcomes whose
# observed count is r ("min"), with the other outcomes' counts larger:
# visit(r, min, choices, sizes), where `sizes` is the array of union sizes
# over the other outcomes' runs.
walk_pieces <- function(ax, open_only, visit){
  d <- length(ax$axes)
  for(r in ax$r_min:(ax$need - 1)){
    choices <- all_choices(ax, r, open_only)
    has_min <- sapply(choices, function(ch) any(ch$is_min))
    for(code in seq_len(2^d - 1)){
      min <- bitwAnd(code, 2^(seq_len(d) - 1)) > 0
      if(any(min & !has_min)) next
      rest <- lapply(which(!min), function(i) choices[[i]]$sets[!choices[[i]]$is_min, , drop = FALSE])
      if(any(sapply(rest, nrow) == 0)) next
      base <- rep(FALSE, ncol(choices[[1]]$sets))
      for(i in which(min)) base <- base | choices[[i]]$sets[1, ]
      visit(r, min, choices, union_sizes(base, rest))
    }
  }
}


#' Is a shift in the exact Tippett confidence set?
#'
#' @param ax Output of [exact_axes()]
#' @param shift One shift value per outcome
#' @return TRUE or FALSE. The attribute "count" is the number of labellings
#'   that count against the observed one (p-value = count / (N + 1)); it is
#'   NA where membership is decided without it.
#' @export
exact_member <- function(ax, shift){
  if(ax$empty) return(structure(FALSE, count = NA))
  face <- mapply(face_of, ax$axes, shift)
  below <- face == 0
  if(any(below & sapply(ax$axes, `[[`, "below_out"))) return(structure(FALSE, count = NA))
  face[below] <- 2                         # nothing changes below the first break
  r <- min(mapply(face_r, ax$axes, face))
  if(r >= ax$need) return(structure(TRUE, count = NA))
  members <- lapply(seq_along(face), function(i){
    runs <- level_runs(ax$axes[[i]], r)
    runs$lines[runs$sets[findInterval(face[i], runs$first), ]]
  })
  count <- length(unique(unlist(members)))
  structure(count >= ax$need, count = count)
}


#' Textbook-rule Tippett p-value at a shift
#'
#' The observed labelling and the relabellings are ranked together (compare
#' [npc_shift_p()], which ranks each relabelling among the relabellings only
#' and so can be larger by 1 / (N + 1) or more).
#'
#' Where the p-value is at most `need / (N + 1)` and no coordinate is below
#' its axis it is read off the prepared axes, with ties exactly as they are
#' at crossing points. Elsewhere it is recomputed from the lines in floating
#' point; there the shift is in the set (or not) whatever the rounding.
#'
#' @param ax Output of [exact_axes()]
#' @param shift One shift value per outcome
#' @return The p-value
#' @export
exact_p <- function(ax, shift){
  count <- attr(exact_member(ax, shift), "count")
  if(!is.na(count)) return(count / (ax$reps + 1))
  s <- c(0, ax$lines$moved)
  smallest <- rep(Inf, ax$reps + 1)
  for(i in seq_along(shift)){
    x <- c(ax$lines$obs[i], ax$lines$sums[, i])
    x[s == 0] <- x[1]
    height <- x + shift[i] * s
    smallest <- pmin(smallest, length(height) + 1 - rank(height, ties.method = "min"))
  }
  mean(smallest <= smallest[1])
}


#' Lower end of the exact Tippett set on one outcome
#'
#' The smallest shift on one outcome that the set allows, over all values of
#' the other outcomes: the lower end of the set's projection.
#'
#' With two outcomes the answer is found by one pass along the other axis.
#' With more it is a search over one run per other outcome, cut short by
#' bounds; if the search exceeds `max_nodes` steps the result is an interval.
#'
#' @param ax Output of [exact_axes()]
#' @param outcome Which outcome (its position)
#' @param max_nodes Give up a search after this many steps
#' @return `c(low, high, nodes)`: the lower end is between `low` and `high`
#'   (equal when the search finished); `nodes` is the number of search steps.
#'   The attribute "at" gives, for `high`, a shift in the closure of the set
#'   that attains it.
#' @export
exact_lower_end <- function(ax, outcome, max_nodes = 2e5){
  if(ax$empty) return(c(low = Inf, high = Inf, nodes = 0))
  d <- length(ax$axes)
  axis <- ax$axes[[outcome]]
  others <- setdiff(seq_len(d), outcome)
  state <- new.env()
  state$nodes <- 0; state$max <- max_nodes
  best <- Inf; best_at <- NULL; unknown <- Inf

  # Above every level: all observed counts at least `need`
  corner <- sapply(ax$axes, function(a) if(any(a$r >= ax$need)) a$breaks[match(TRUE, a$r >= ax$need)] else NA)
  if(!anyNA(corner)){ best <- corner[outcome]; best_at <- corner }

  # Can the union reach `need`, with this outcome's choice fixed?
  # Returns a shift that does it, or NULL.
  try_choice <- function(choices, pick){
    mine <- choices[[outcome]]
    state$gave_up <- FALSE
    state$pick <- integer(d)
    for(i in seq_len(d)) choices[[i]]$id <- i
    if(!can_reach(mine$sets[pick, ], mine$is_min[pick], choices[others], ax$need, state)){
      if(state$gave_up) unknown <<- min(unknown, mine$lower[pick])
      return(NULL)
    }
    state$pick[outcome] <- pick
    mapply(function(ch, i) ch$lower[i], choices, state$pick)
  }

  # If every level of this outcome is also a level of every other outcome,
  # the lower end is attained with this outcome's count the smallest, and
  # "reachable" is monotone in the level: bisection (see the note, Theorem 5)
  all_levels <- ax$r_min:(ax$need - 1)
  levels <- function(a) intersect(all_levels, a$r)
  mine <- levels(axis)
  if(!anyNA(corner) && all(sapply(ax$axes[others], function(a) all(mine %in% levels(a))))){
    low <- 0; high <- length(mine) + 1         # level mine[high] is reachable (or the corner is)
    while(high - low > 1){
      middle <- (low + high) %/% 2
      at <- try_choice(all_choices(ax, mine[middle]), 1)
      if(!is.null(at)){ high <- middle; best <- at[outcome]; best_at <- at } else low <- middle
    }
  } else {
    # Ties with the observed line: try every level, lowest first, and at
    # each level this outcome's choices from the lowest up
    for(r in all_levels){
      choices <- all_choices(ax, r)
      for(pick in order(choices[[outcome]]$lower)){
        if(choices[[outcome]]$lower[pick] >= best) break
        at <- try_choice(choices, pick)
        if(!is.null(at)){ best <- at[outcome]; best_at <- at; break }
      }
    }
  }
  structure(c(low = min(best, unknown), high = best, nodes = state$nodes), at = best_at)
}


# Is there one choice per remaining outcome whose union with `current` has
# at least `need` members, with at least one "min" choice overall?
# Depth-first; a branch is dropped when even the best gain on every
# remaining outcome cannot reach `need`. The choices made are left in
# state$pick.
can_reach <- function(current, has_min, choices, need, state){
  size <- sum(current)
  if(any(sapply(choices, function(ch) length(ch$from)) == 0)) return(FALSE)
  if(has_min && size >= need){                      # done: any choice will do for the rest
    for(ch in choices) state$pick[ch$id] <- 1
    return(TRUE)
  }
  if(length(choices) == 0) return(FALSE)
  if(!has_min && !any(sapply(choices, function(ch) any(ch$is_min)))) return(FALSE)
  free <- !current
  gains <- lapply(choices, function(ch) rowSums(ch$sets[, free, drop = FALSE]))
  best <- sapply(gains, max)
  if(size + sum(best) < need) return(FALSE)
  # gain each outcome must bring if all the others bring their best
  enough <- need - size - sum(best) + best
  # branch on the outcome with the fewest choices that bring enough
  branch <- which.min(mapply(function(g, e) sum(g >= e), gains, enough))
  ch <- choices[[branch]]
  gain <- gains[[branch]]
  for(i in order(gain, decreasing = TRUE)){
    if(gain[i] < enough[branch]) break
    state$nodes <- state$nodes + 1
    if(state$nodes > state$max){ state$gave_up <- TRUE; return(FALSE) }
    if(can_reach(current | ch$sets[i, ], has_min || ch$is_min[i], choices[-branch], need, state)){
      state$pick[ch$id] <- i
      return(TRUE)
    }
  }
  FALSE
}


#' The exact Tippett confidence set as a list of cells
#'
#' Each cell is a product of intervals, one per outcome, on which the
#' p-value is constant. By default only open cells inside the set are
#' returned: the set contains their union and is contained in the union of
#' their closures, so the two differ by a set of volume zero. With
#' `open_only = FALSE` the points where lines cross are cells of their own,
#' and the result is the set itself (each end of each interval marked as
#' included or not).
#'
#' The number of cells grows quickly with the number of outcomes; this is
#' meant for two or three.
#'
#' @param ax Output of [exact_axes()]
#' @param open_only Leave out cells that have a crossing point as a coordinate
#' @param keep "in" for the cells in the set; "out" for the cells outside it
#'   on which every observed count is at least `ax$r_min` (usually far
#'   fewer: the set is the rectangle of shifts at or above `breaks[1]` on
#'   every outcome, minus these); "all" for both
#' @param max_cells Stop if more cells than this would be returned
#' @return A data frame with one row per cell: `lower_i`, `upper_i` for each
#'   outcome (`lower_closed_i`, `upper_closed_i` too unless `open_only`),
#'   `r` (smallest observed count; `ax$need` for the corner cell where
#'   every observed count is at least `ax$need`), `count` (labellings that
#'   count against the observed one; p = count / (N + 1); NA for the corner
#'   cell) and `status`
#' @export
exact_set <- function(ax, open_only = TRUE, keep = c("in", "out", "all"), max_cells = 2e6){
  keep <- match.arg(keep)
  d <- length(ax$axes)
  found <- list()
  total <- 0
  if(ax$empty) return(NULL)
  walk_pieces(ax, open_only, function(r, min, choices, sizes){
    which_cells <- switch(keep, "in" = which(sizes >= ax$need), out = which(sizes < ax$need),
                          all = seq_along(sizes))
    total <<- total + length(which_cells)
    if(total > max_cells) stop("more than max_cells cells")
    if(length(which_cells) == 0) return()
    index <- arrayInd(which_cells, if(is.null(dim(sizes))) length(sizes) else dim(sizes))
    cell <- data.frame(r = rep(r, length(which_cells)), count = sizes[which_cells])
    column <- 0
    for(i in seq_len(d)){
      ch <- choices[[i]]
      if(min[i]) pick <- rep(1, nrow(cell)) else {
        column <- column + 1
        pick <- which(!ch$is_min)[index[, column]]
      }
      cell[[paste0("from_", i)]] <- ch$from[pick]
      cell[[paste0("to_", i)]] <- ch$to[pick]
    }
    found[[length(found) + 1]] <<- cell
  })
  # the corner: every observed count at least `need`
  corner <- sapply(ax$axes, function(a) match(TRUE, a$r >= ax$need))
  if(!anyNA(corner) && keep != "out"){
    cell <- data.frame(r = ax$need, count = NA)
    for(i in seq_len(d)){
      cell[[paste0("from_", i)]] <- 2 * corner[i] - !open_only
      cell[[paste0("to_", i)]] <- 2 * length(ax$axes[[i]]$breaks)
    }
    found[[length(found) + 1]] <- cell
  }
  if(length(found) == 0) return(NULL)
  found <- do.call(rbind, found)
  cells <- found[c("r", "count")]
  for(i in seq_len(d)){
    limits <- face_limits(ax$axes[[i]], found[[paste0("from_", i)]], found[[paste0("to_", i)]])
    if(open_only) limits <- limits[c("lower", "upper")]
    names(limits) <- paste0(names(limits), "_", i)
    cells <- cbind(cells, limits)
  }
  cells$status <- ifelse(is.na(cells$count) | cells$count >= ax$need, "in", "out")
  cells
}


#' Volume of the exact Tippett confidence set inside a window
#'
#' The set is unbounded above, so its volume is only defined in a window.
#' Nothing is stored per cell, so this also works where [exact_set()] would
#' return too many cells.
#'
#' @param ax Output of [exact_axes()]
#' @param lower,upper Corners of the window, one value per outcome
#' @return The volume, with attributes "cells" (open cells looked at) and
#'   "cells_in" (those in the set, the corner cell included)
#' @export
exact_volume <- function(ax, lower, upper){
  if(ax$empty) return(structure(0, cells = 0, cells_in = 0))
  d <- length(ax$axes)
  stopifnot(upper <= sapply(ax$axes, `[[`, "upper"))
  # length of each choice's interval inside the window
  inside <- function(lo, hi, i) pmax(0, pmin(hi, upper[i]) - pmax(lo, lower[i]))
  volume <- 0; cells <- 0; cells_in <- 0
  walk_pieces(ax, TRUE, function(r, min, choices, sizes){
    lengths <- lapply(seq_len(d), function(i) inside(choices[[i]]$lower, choices[[i]]$upper, i))
    fixed <- prod(mapply(function(len, ch) len[1], lengths[min], choices[min]))
    rest <- mapply(function(len, ch) len[!ch$is_min], lengths[!min], choices[!min], SIMPLIFY = FALSE)
    weight <- if(length(rest)) Reduce(outer, rest) else 1
    volume <<- volume + fixed * sum(weight[sizes >= ax$need])
    cells <<- cells + length(sizes)
    cells_in <<- cells_in + sum(sizes >= ax$need)
  })
  corner <- sapply(ax$axes, function(a) if(any(a$r >= ax$need)) a$breaks[match(TRUE, a$r >= ax$need)] else NA)
  if(!anyNA(corner)){
    volume <- volume + prod(pmax(0, upper - pmax(corner, lower)))
    cells_in <- cells_in + 1
  }
  structure(volume, cells = cells + 1, cells_in = cells_in)
}


#' Size of the exact description, without building it
#'
#' @param ax Output of [exact_axes()]
#' @return A list: `breaks` (per outcome), `runs` (levels by outcomes: number
#'   of open runs of S(r) where the observed count is larger than r) and
#'   `cells` (number of open cells [exact_set()] would look at)
#' @export
exact_size <- function(ax){
  levels <- ax$r_min:(ax$need - 1)
  count <- function(r) sapply(ax$axes, function(a){
    ch <- level_choices(a, r, TRUE)
    c(any(ch$is_min), sum(!ch$is_min))
  })
  cells <- 1
  runs <- matrix(0, length(levels), length(ax$axes), dimnames = list(levels, NULL))
  for(r in levels){
    n <- count(r)
    runs[as.character(r), ] <- n[2, ]
    cells <- cells + prod(n[1, ] + n[2, ]) - prod(n[2, ])
  }
  list(breaks = sapply(ax$axes, function(a) length(a$breaks)), runs = runs, cells = cells)
}
