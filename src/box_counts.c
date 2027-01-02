/* Compiled versions of count_at_least() and rank_range() in R/box_set.R.
 * The R versions are the reference; these give the same numbers faster.
 *
 * Lines are passed in slope groups (see slope_groups() in R): xs holds the
 * intercepts sorted within each group, group g occupying positions
 * start[g] .. start[g + 1] - 1, and slope[g] is the group's slope.
 */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include <R_ext/Rdynload.h>

/* number of entries of the sorted array x[0 .. n-1] that are below t */
static int count_below(const double *x, int n, double t)
{
  int lo = 0, hi = n;
  while (lo < hi) {
    int mid = (lo + hi) / 2;
    if (x[mid] < t) lo = mid + 1; else hi = mid;
  }
  return lo;
}

/* number of entries of the sorted array x[0 .. n-1] that are at most t */
static int count_at_most(const double *x, int n, double t)
{
  int lo = 0, hi = n;
  while (lo < hi) {
    int mid = (lo + hi) / 2;
    if (x[mid] <= t) lo = mid + 1; else hi = mid;
  }
  return lo;
}

/* For each target line (xt, kt): the number of lines at least as high as it
 * at both ends of [a, b]. */
SEXP C_count_at_least(SEXP xs_, SEXP start_, SEXP slope_, SEXP xt_, SEXP kt_,
                      SEXP a_, SEXP b_)
{
  const double *xs = REAL(xs_), *slope = REAL(slope_);
  const double *xt = REAL(xt_), *kt = REAL(kt_);
  const int *start = INTEGER(start_);
  int groups = LENGTH(slope_), targets = LENGTH(xt_);
  double a = asReal(a_), b = asReal(b_);

  SEXP total_ = PROTECT(allocVector(REALSXP, targets));
  double *total = REAL(total_);
  for (int t = 0; t < targets; t++) {
    int count = 0;
    for (int g = 0; g < groups; g++) {
      double at_a = a * (kt[t] - slope[g]), at_b = b * (kt[t] - slope[g]);
      double threshold = xt[t] + (at_a > at_b ? at_a : at_b);
      int size = start[g + 1] - start[g];
      count += size - count_below(xs + start[g], size, threshold);
    }
    total[t] = count;
  }
  UNPROTECT(1);
  return total_;
}

/* For each target line: the smallest and the largest number of lines at
 * least as high as it at any one theta in [a, b]. Returns a matrix with
 * columns (smallest, largest). See rank_range() in R for the argument. */
SEXP C_rank_range(SEXP xs_, SEXP start_, SEXP slope_, SEXP xt_, SEXP kt_,
                  SEXP a_, SEXP b_, SEXP tol_)
{
  const double *xs = REAL(xs_), *slope = REAL(slope_);
  const double *xt = REAL(xt_), *kt = REAL(kt_);
  const int *start = INTEGER(start_);
  int groups = LENGTH(slope_), targets = LENGTH(xt_), lines = LENGTH(xs_);
  double a = asReal(a_), b = asReal(b_), tol = asReal(tol_);

  SEXP range_ = PROTECT(allocMatrix(REALSXP, targets, 2));
  double *smallest = REAL(range_), *largest = REAL(range_) + targets;
  /* where the lines that overtake the target (up) or are overtaken by it
     (down) inside the interval meet it */
  double *up = (double *) R_alloc(lines, sizeof(double));
  double *down = (double *) R_alloc(lines, sizeof(double));

  for (int t = 0; t < targets; t++) {
    int always = 0, n_up = 0, n_down = 0;
    for (int g = 0; g < groups; g++) {
      const double *x = xs + start[g];
      int size = start[g + 1] - start[g];
      double steeper = slope[g] - kt[t];
      int below_a = count_below(x, size, xt[t] - a * steeper);
      int below_b = count_below(x, size, xt[t] - b * steeper);
      if (steeper > 0) {          /* below_b <= below_a: these catch up */
        always += size - below_a;
        for (int l = below_b; l < below_a; l++) up[n_up++] = (xt[t] - x[l]) / steeper;
      } else {                    /* below_a <= below_b: these fall behind */
        always += size - below_b;
        for (int l = below_a; l < below_b; l++) down[n_down++] = (xt[t] - x[l]) / steeper;
      }
    }
    if (n_up > 1) R_rsort(up, n_up);
    if (n_down > 1) R_rsort(down, n_down);

    /* The count beyond `always` is  #{up <= theta} + #{down >= theta}.
       It is largest at a meeting point; smallest at an end of the interval
       or just after a meeting point. Meeting points closer than tol are
       treated as if in whichever order makes the range wider. */
    int least = n_up < n_down ? n_up : n_down, most = 0;
    for (int e = 0; e < n_up; e++) {
      double theta = up[e];
      int high = count_at_most(up, n_up, theta) + n_down - count_below(down, n_down, theta - tol);
      int low  = count_at_most(up, n_up, theta) + n_down - count_at_most(down, n_down, theta + tol);
      if (high > most) most = high;
      if (low < least) least = low;
    }
    for (int e = 0; e < n_down; e++) {
      double theta = down[e];
      int high = count_at_most(up, n_up, theta + tol) + n_down - count_below(down, n_down, theta);
      int low  = count_at_most(up, n_up, theta - tol) + n_down - count_at_most(down, n_down, theta);
      if (high > most) most = high;
      if (low < least) least = low;
    }
    smallest[t] = always + least;
    largest[t] = always + most;
  }
  UNPROTECT(1);
  return range_;
}

/* in ray_sweep.c */
SEXP C_ray_sweep(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef call_methods[] = {
  {"C_count_at_least", (DL_FUNC) &C_count_at_least, 7},
  {"C_rank_range", (DL_FUNC) &C_rank_range, 8},
  {"C_ray_sweep", (DL_FUNC) &C_ray_sweep, 11},
  {NULL, NULL, 0}
};

void R_init_permutest(DllInfo *dll)
{
  R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
