# Tests of the exact Tippett set (R/exact_set.R) against a brute-force
# textbook-rule p-value that shares no code with it.

# Brute force: all N + 1 labellings ranked together, >=. The shift on
# outcome i is num[i] / den[i]; everything is multiplied by den, so with
# integer data and integer num, den every comparison is exact.
# A relabelling that moves nobody is given the observed statistic.
textbook_p <- function(lines, num, den = rep(1, length(num))){
  s <- c(0, lines$moved)
  smallest <- rep(Inf, length(s))
  for(i in seq_along(num)){
    x <- c(lines$obs[i], lines$sums[, i])
    x[s == 0] <- x[1]
    height <- den[i] * x + num[i] * s
    smallest <- pmin(smallest, colSums(outer(height, height, ">=")))
  }
  mean(smallest <= smallest[1])
}

# Data: d equicorrelated outcomes, shift 1; "normal", "integer" or "ratings" (1 to 5)
test_lines <- function(n_treated, n_control, d, kind, reps, seed){
  set.seed(seed)
  n <- n_treated + n_control
  z <- sqrt(0.5) * rnorm(n) + sqrt(0.5) * matrix(rnorm(n * d), n, d)
  y <- switch(kind, normal = z, integer = round(3 + 2 * z), ratings = pmin(pmax(round(3 + z), 1), 5))
  df <- data.frame(group = rep(c("t", "c"), c(n_treated, n_control)), y)
  df[df$group == "t", -1] <- df[df$group == "t", -1] + 1
  shift_lines(df, "group", names(df)[-1], relabel_set(df, "group", reps = reps))
}

# A break of an axis as a fraction num / den with a small denominator
as_fraction <- function(value, largest){
  den <- which(abs(round(value * seq_len(largest)) / seq_len(largest) - value) < 1e-9)[1]
  c(round(value * den), den)
}

# exact_p() against brute force at `n_points` shifts, about half of the
# coordinates on breaks. Returns the number of disagreements.
count_point_errors <- function(lines, n_points, exact_data, alpha = 0.05){
  ax <- exact_axes(lines, alpha)
  d <- length(ax$axes)
  largest <- max(lines$moved)
  errors <- 0
  for(t in seq_len(n_points)){
    num <- den <- numeric(d)
    for(i in seq_len(d)){
      breaks <- ax$axes[[i]]$breaks
      if(runif(1) < 0.5){
        value <- breaks[sample.int(min(length(breaks), 60), 1)]    # low breaks: near the boundary
        if(exact_data){
          fraction <- as_fraction(value, largest)
          num[i] <- fraction[1]; den[i] <- fraction[2]
        } else {                           # floating point: just beside the break
          num[i] <- value + sample(c(-1, 1), 1) * 1e-7; den[i] <- 1
        }
      } else {
        num[i] <- if(exact_data) sample(-64:192, 1) else runif(1, breaks[1] - 0.2, breaks[1] + 1.5)
        den[i] <- if(exact_data) 32 else 1
      }
    }
    member <- exact_member(ax, num / den)
    reference <- textbook_p(lines, num, den)
    # the p-value where the axes give it, membership everywhere
    wrong <- (member != (reference > alpha)) ||
      (!is.na(attr(member, "count")) && abs(exact_p(ax, num / den) - reference) > 1e-12)
    errors <- errors + wrong
  }
  errors
}

test_that("exact_p and exact_member equal the brute-force textbook p-value", {
  set.seed(101)
  for(kind in c("normal", "integer", "ratings")){
    for(d in 1:4){
      expect_equal(count_point_errors(test_lines(6, 6, d, kind, 19, 10 * d + 1), 60, kind != "normal", 0.2), 0)
      expect_equal(count_point_errors(test_lines(8, 10, d, kind, 99, 10 * d + 2), 150, kind != "normal"), 0)
      expect_equal(count_point_errors(test_lines(10, 10, d, kind, 199, 10 * d + 3), 150, kind != "normal"), 0)
    }
    expect_equal(count_point_errors(test_lines(25, 25, 2, kind, 999, 4), 40, kind != "normal"), 0)
    expect_equal(count_point_errors(test_lines(15, 30, 3, kind, 999, 5), 40, kind != "normal"), 0)
  }
})

test_that("duplicated relabellings and the identity relabelling are handled", {
  set.seed(102)
  df <- data.frame(group = rep(c("t", "c"), each = 4), y1 = c(3, 5, 4, 6, 1, 2, 2, 4), y2 = c(2, 4, 4, 5, 3, 1, 2, 2))
  perm_set <- relabel_set(df, "group", reps = 99)          # 70 distinct labellings: many repeats
  perm_set[1, ] <- df$group
  lines <- shift_lines(df, "group", c("y1", "y2"), perm_set)
  expect_equal(count_point_errors(lines, 300, TRUE), 0)
  expect_equal(count_point_errors(lines, 300, TRUE, alpha = 0.3), 0)
})

# One shift inside a cell: a point inside each side (not the middle, which
# can be a crossing point with integer data), or the point itself
cell_middle <- function(cells, row, d) sapply(seq_len(d), function(i){
  lower <- cells[[paste0("lower_", i)]][row]; upper <- cells[[paste0("upper_", i)]][row]
  if(is.infinite(upper)) lower + 1 / sqrt(7) else lower + (upper - lower) / sqrt(7)
})

test_that("cells of exact_set agree with exact_member, and tile the region", {
  set.seed(103)
  for(kind in c("normal", "integer")) for(d in 2:3){
    lines <- test_lines(8, 8, d, kind, if(d == 2) 199 else 99, 20 + d)
    ax <- exact_axes(lines)
    for(open_only in c(TRUE, FALSE)){
      cells <- exact_set(ax, open_only = open_only, keep = "all")
      rows <- sample(nrow(cells), min(nrow(cells), 300))
      inside <- sapply(rows, function(row) exact_member(ax, cell_middle(cells, row, d)))
      expect_equal(inside, cells$status[rows] == "in")
    }
    # every shift with all observed counts at least r_min is in exactly one cell
    lowest <- sapply(ax$axes, function(a) a$breaks[1])
    for(t in 1:200){
      shift <- sapply(ax$axes, function(a) if(runif(1) < 0.5) sample(a$breaks, 1) else
        runif(1, a$breaks[1], a$breaks[min(40, length(a$breaks))]))
      holds <- rep(TRUE, nrow(cells))
      for(i in seq_len(d)){
        lower <- cells[[paste0("lower_", i)]]; upper <- cells[[paste0("upper_", i)]]
        holds <- holds & (shift[i] > lower | (shift[i] == lower & cells[[paste0("lower_closed_", i)]])) &
                         (shift[i] < upper | (shift[i] == upper & cells[[paste0("upper_closed_", i)]]))
      }
      expect_equal(sum(holds), 1)
      expect_equal(cells$status[holds] == "in", as.logical(exact_member(ax, shift)))
    }
    expect_equal(exact_size(ax)$cells, nrow(exact_set(ax, keep = "all")))
  }
})

test_that("exact_lower_end and exact_volume agree with the list of cells", {
  for(kind in c("normal", "integer", "ratings")) for(d in 2:3){
    lines <- test_lines(8, 8, d, kind, if(d == 2) 199 else 99, 30 + d)
    ax <- exact_axes(lines)
    cells <- exact_set(ax)
    for(i in seq_len(d)){
      end <- exact_lower_end(ax, i)
      expect_equal(end[["low"]], end[["high"]])
      expect_equal(end[["high"]], min(cells[[paste0("lower_", i)]]))
      # the shift reported is in the closure of the set: just above it is in the set
      expect_true(exact_member(ax, attr(end, "at") + 1e-7))
    }
    lower <- sapply(ax$axes, function(a) a$breaks[1]) - 0.25
    upper <- lower + 2
    sides <- sapply(seq_len(d), function(i)
      pmax(0, pmin(cells[[paste0("upper_", i)]], upper[i]) - pmax(cells[[paste0("lower_", i)]], lower[i])))
    expect_equal(as.numeric(exact_volume(ax, lower, upper)), sum(apply(sides, 1, prod)))
  }
})

test_that("with one outcome the set is the usual one-sided interval", {
  set.seed(104)
  lines <- test_lines(10, 10, 1, "normal", 199, 40)
  ax <- exact_axes(lines)
  # smallest shift with at least 11 of the 200 labellings at or above the observed one
  crossing <- sort((lines$obs - lines$sums[lines$moved > 0, 1]) / lines$moved[lines$moved > 0])
  bound <- crossing[11 - 1 - sum(lines$moved == 0)]
  expect_equal(exact_lower_end(ax, 1)[["high"]], bound)
  expect_true(exact_member(ax, bound))
  expect_false(exact_member(ax, bound - 1e-9))
})

# Textbook-rule bounds on the Tippett p-value over a box, written out line
# by line (the installed npc_box_p() uses the other counting rule).
textbook_box_p <- function(lines, lower, upper){
  s <- c(0, lines$moved)
  low <- high <- matrix(0, length(s), length(lower))
  for(i in seq_along(lower)){
    x <- c(lines$obs[i], lines$sums[, i])
    x[s == 0] <- x[1]
    at_lower <- outer(x + lower[i] * s, x + lower[i] * s, ">=")
    at_upper <- outer(x + upper[i] * s, x + upper[i] * s, ">=")
    low[, i]  <- colSums(at_lower & at_upper)        # at least as high at both ends
    high[, i] <- colSums(at_lower | at_upper)        # at either end
  }
  smallest <- function(counts) apply(counts, 1, min)
  c(p_low  = mean(smallest(high) <= min(low[1, ])),
    p_high = mean(smallest(low) <= min(high[1, ])))
}

test_that("decided boxes agree with the exact set", {
  set.seed(105)
  for(kind in c("normal", "integer")){
    lines <- test_lines(10, 10, 2, kind, 199, 50)
    ax <- exact_axes(lines)
    corner <- floor(sapply(ax$axes, function(a) a$breaks[1])) - 0.5   # binary fractions: exact arithmetic
    side <- 2 / 16
    checked <- 0
    for(a in 0:15) for(b in 0:15){
      lower <- corner + side * c(a, b)
      p <- textbook_box_p(lines, lower, lower + side)
      if(p[["p_low"]] <= 0.05 && p[["p_high"]] > 0.05) next
      shifts <- rbind(lower, lower + side, lower + side / 2,
                      cbind(runif(5, lower[1], lower[1] + side), runif(5, lower[2], lower[2] + side)))
      expect_true(all(apply(shifts, 1, function(shift) exact_member(ax, shift)) == (p[["p_low"]] > 0.05)))
      checked <- checked + 1
    }
    expect_gt(checked, 100)
    # An "out" box of npc_box_set() holds no shift of the exact set (under
    # either rule: the package-rule p-value is never below the textbook one)
    boxes <- npc_box_set(lines, corner, corner + 2, max_depth = 5)
    out <- boxes[boxes$status == "out", ]
    cells <- exact_set(ax)
    for(row in seq_len(nrow(out)))
      expect_false(any(cells$lower_1 < out$upper_1[row] & cells$upper_1 > out$lower_1[row] &
                       cells$lower_2 < out$upper_2[row] & cells$upper_2 > out$lower_2[row]))
  }
})

test_that("an upper limit on the shifts changes nothing below it", {
  set.seed(106)
  for(kind in c("normal", "integer")){
    lines <- test_lines(10, 10, 2, kind, 199, 60)
    whole <- exact_axes(lines)
    lowest <- sapply(whole$axes, function(a) a$breaks[1])
    part <- exact_axes(lines, upper = lowest + 1.5)
    expect_lt(length(part$axes[[1]]$breaks), length(whole$axes[[1]]$breaks))
    for(t in 1:200){
      shift <- sapply(part$axes, function(a) if(runif(1) < 0.5) sample(a$breaks, 1) else
        runif(1, a$breaks[1] - 0.2, a$upper))
      expect_equal(exact_p(part, shift), exact_p(whole, shift))
    }
    expect_equal(as.numeric(exact_volume(part, lowest - 0.5, lowest + 1.5)),
                 as.numeric(exact_volume(whole, lowest - 0.5, lowest + 1.5)))
  }
})


# ---- against the package's own textbook rule (npc_shift_p, npc_box_set) ----

# Shifts for comparing the two codes. On exact data: breaks that are binary
# fractions (the shifted sums are then exact, so ties are true ties in both
# codes), points of a grid of sixteenths, and random points. On continuous
# data: random points and points just beside a break.
comparison_shifts <- function(ax, n_points, exact_data){
  d <- length(ax$axes)
  t(sapply(seq_len(n_points), function(t) sapply(seq_len(d), function(i){
    breaks <- ax$axes[[i]]$breaks
    low <- breaks[seq_len(min(length(breaks), 80))]
    dyadic <- low[abs(low * 64 - round(low * 64)) < 1e-12]
    kind <- sample(3, 1)
    if(exact_data && kind == 1 && length(dyadic) > 0) return(round(dyadic[sample.int(length(dyadic), 1)] * 64) / 64)
    if(!exact_data && kind == 1) return(low[sample.int(length(low), 1)] + sample(c(-1, 1), 1) * 1e-7)
    if(exact_data && kind == 2) return(round(runif(1, breaks[1] - 0.5, breaks[1] + 2) * 16) / 16)
    runif(1, breaks[1] - 0.5, breaks[1] + 2)
  })))
}

test_that("exact_p and exact_member agree with npc_shift_p(rule = 'textbook')", {
  set.seed(107)
  on_break <- 0
  for(kind in c("normal", "integer", "ratings")){
    for(d in 1:3){
      lines <- test_lines(8, 8, d, kind, 199, 60 + d)
      ax <- exact_axes(lines, alpha = 0.05)
      shifts <- matrix(comparison_shifts(ax, 80, kind != "normal"), ncol = d)
      for(row in seq_len(nrow(shifts))){
        shift <- shifts[row, ]
        p <- npc_shift_p(lines, shift, "tippett", rule = "textbook")
        expect_equal(exact_p(ax, shift), p)
        expect_identical(as.vector(exact_member(ax, shift)), p > 0.05)
        on_break <- on_break + any(sapply(seq_len(d), function(i) shift[i] %in% ax$axes[[i]]$breaks))
      }
    }
  }
  expect_gt(on_break, 100)        # many of the shifts really were on breaks
})

test_that("decided boxes of npc_box_set(rule = 'textbook') agree with exact_member", {
  set.seed(108)
  for(kind in c("normal", "integer", "ratings")){
    for(d in 2:3){
      lines <- test_lines(10, 10, d, kind, 199, 70 + d)
      ax <- exact_axes(lines)
      corner <- floor(sapply(ax$axes, function(a) a$breaks[1])) - 0.5   # binary fractions
      boxes <- npc_box_set(lines, corner, corner + 2, combn = "tippett", max_depth = 7 - d, rule = "textbook")
      decided <- boxes[boxes$status != "undecided", ]
      expect_gt(sum(decided$status == "in"), 5)
      expect_gt(sum(decided$status == "out"), 5)
      for(row in seq_len(nrow(decided))){
        lower <- unlist(decided[row, paste0("lower_", seq_len(d))])
        upper <- unlist(decided[row, paste0("upper_", seq_len(d))])
        # the two corners, the centre and three random points (faces are part of a box)
        shifts <- rbind(lower, upper, (lower + upper) / 2,
                        matrix(runif(3 * d, lower, upper), 3, d, byrow = TRUE))
        member <- apply(shifts, 1, function(shift) exact_member(ax, shift))
        expect_true(all(member == (decided$status[row] == "in")))
      }
    }
  }
})
