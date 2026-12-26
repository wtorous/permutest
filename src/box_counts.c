/* Compiled version of count_at_least() in R/box_set.R.
 * The R version is the reference; this gives the same numbers faster.
 *
 * Lines are passed in slope groups (see slope_groups() in R): xs holds the
 * intercepts sorted within each group, group g occupying positions
 * start[g] .. start[g + 1] - 1, and slope[g] is the group's slope.
 */
#include <R.h>
#include <Rinternals.h>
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

static const R_CallMethodDef call_methods[] = {
  {"C_count_at_least", (DL_FUNC) &C_count_at_least, 7},
  {NULL, NULL, 0}
};

void R_init_permutest(DllInfo *dll)
{
  R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
