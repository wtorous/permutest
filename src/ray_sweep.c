/* Compiled version of ray_sweep_r() in R/ray_profile.R. The R version is
 * the reference; this gives the same numbers faster.
 *
 * cnt[j, k] = number of labellings at least as high as labelling j on
 * outcome k (labelling 1 is the observed one). A meeting of two lines of
 * one outcome is two steps: AT the meeting the rows on the shallower line
 * start counting the rows on the steeper line; just AFTER it the rows on
 * the steeper line stop counting the rows on the shallower line.
 * Meetings come sorted by time; group g holds meetings
 * group_end[g - 1] + 1 .. group_end[g] (1-based), all at the same time.
 *
 * mode 1: Tippett, combined statistic = - smallest count
 * mode 2: Fisher / Liptak, = round(mult * sum_k score[count_k], 9)
 *
 * Returns, as one vector: the number of labellings whose combined
 * statistic reaches the observed one before the first group, then for each
 * group that number AT the meeting time, then for each group AFTER it.
 */
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Utils.h>

SEXP C_ray_sweep(SEXP cnt_, SEXP col_, SEXP shallow_, SEXP steep_, SEXP group_end_,
                 SEXP line_start_, SEXP line_rows_, SEXP size_, SEXP mode_,
                 SEXP score_, SEXP mult_)
{
  const int rows = nrows(cnt_), cols = ncols(cnt_);
  const int *col = INTEGER(col_), *shallow = INTEGER(shallow_), *steep = INTEGER(steep_);
  const int *group_end = INTEGER(group_end_), groups = LENGTH(group_end_);
  const int *line_start = INTEGER(line_start_), *line_rows = INTEGER(line_rows_);
  const int *size = INTEGER(size_);
  const int mode = asInteger(mode_);
  const double *score = REAL(score_), mult = asReal(mult_);

  /* working copy of the counts, one labelling after another */
  int *cnt = (int *) R_alloc((size_t) rows * cols, sizeof(int));
  for (int j = 0; j < rows; j++)
    for (int k = 0; k < cols; k++) cnt[(size_t) j * cols + k] = INTEGER(cnt_)[j + (size_t) rows * k];

  double *comb = (double *) R_alloc(rows, sizeof(double));
  char *dirty = (char *) R_alloc(rows, sizeof(char));
  int *dirty_list = (int *) R_alloc(rows, sizeof(int));
  int n_dirty = 0, reach = 0;

  #define COMBINE(j, out) do {                                            \
    const int *c = cnt + (size_t) (j) * cols;                             \
    if (mode == 1) {                                                      \
      int m = c[0];                                                       \
      for (int k = 1; k < cols; k++) if (c[k] < m) m = c[k];              \
      out = -(double) m;                                                  \
    } else {                                                              \
      long double s = 0;                                                  \
      for (int k = 0; k < cols; k++) s += score[c[k] - 1];                \
      out = fround(mult * (double) s, 9.0);                               \
    }                                                                     \
  } while (0)

  for (int j = 0; j < rows; j++) { COMBINE(j, comb[j]); dirty[j] = 0; }
  for (int j = 0; j < rows; j++) if (comb[j] >= comb[0]) reach++;

  SEXP out_ = PROTECT(allocVector(REALSXP, 2 * (size_t) groups + 1));
  double *out = REAL(out_);
  out[0] = reach;

  int first = 0;                                   /* first meeting of the group, 0-based */
  for (int g = 0; g < groups; g++) {
    if (g % 100000 == 0) R_CheckUserInterrupt();
    int last = group_end[g];                       /* one past the group's last meeting */
    for (int step = 0; step < 2; step++) {
      for (int e = first; e < last; e++) {
        int k = col[e] - 1, a = shallow[e] - 1, b = steep[e] - 1;
        /* step 0: rows on a gain size[b]; step 1: rows on b lose size[a] */
        int target = step == 0 ? a : b, change = step == 0 ? size[b] : -size[a];
        for (int r = line_start[target]; r < line_start[target + 1]; r++) {
          int j = line_rows[r] - 1;
          cnt[(size_t) j * cols + k] += change;
          if (!dirty[j]) { dirty[j] = 1; dirty_list[n_dirty++] = j; }
        }
      }
      /* new combined statistics of the rows that changed */
      int all = 0;
      for (int i = 0; i < n_dirty; i++) {
        int j = dirty_list[i];
        double fresh;
        COMBINE(j, fresh);
        dirty[j] = 0;
        if (j == 0) { if (fresh != comb[0]) { comb[0] = fresh; all = 1; } }
        else {
          if (!all) reach += (fresh >= comb[0]) - (comb[j] >= comb[0]);
          comb[j] = fresh;
        }
      }
      n_dirty = 0;
      if (all) {                                   /* the observed statistic moved: recount */
        reach = 0;
        for (int j = 0; j < rows; j++) if (comb[j] >= comb[0]) reach++;
      }
      out[1 + g + (size_t) step * groups] = reach;
    }
    first = last;
  }
  UNPROTECT(1);
  return out_;
}
