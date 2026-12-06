/* We would like to acknowledge the contributions of the GNU GSL
   authors. In particular, we adapt the GNU GSL B-spline routine
   gsl_bspline.c adding automated support for quantile knots (in
   addition to uniform knots), providing missing functionality for
   derivatives, and for extending the splines beyond their
   endpoints. The source files were downloaded from
   http://www.gnu.org/software/gsl/ version 1.14.*, distributed under
   the terms of the GPL, version 2 or later. */

#include <R.h>
#include <Rinternals.h>
#include <limits.h>
#include <string.h>
#include "gsl_bspline.h"

typedef struct {
    int n, degree, breaks;
    const double *x, *knots;
    const int *order;
    double lo, hi, *out;
    size_t row_stride, col_stride;
    gsl_bspline_workspace *w;
    gsl_bspline_deriv_workspace *dw;
} basis_job;

static void release_basis(void *data)
{
    basis_job *a = data;
    if (a->dw) gsl_bspline_deriv_free(a->dw);
    if (a->w) gsl_bspline_free(a->w);
}

static SEXP fill_basis(void *data)
{
    basis_job *a = data;
    size_t k = (size_t)a->degree + 1;
    a->w = gsl_bspline_alloc(k, a->breaks);
    if (a->knots) {
        gsl_vector knots = {(size_t)a->breaks, 1, (double *)a->knots, NULL, 0};
        gsl_bspline_knots(&knots, a->w);
    } else {
        gsl_bspline_knots_uniform(a->lo, a->hi, a->w);
    }
    /* Only k consecutive basis functions can be nonzero at a site. */
    memset(a->out, 0, (size_t)a->n * a->w->n * sizeof(double));
    for (int i = 0; i < a->n; ++i) {
        if ((i & 16383) == 0) R_CheckUserInterrupt();
        size_t first, last;
        int d = a->order ? a->order[i] : 0;
        if (d < 0 || !R_FINITE(a->x[i])) error("Invalid spline input");
        if (d > a->degree) continue;
        int status;
        if (d) {
            if (!a->dw) a->dw = gsl_bspline_deriv_alloc(k);
            status = gsl_bspline_deriv_eval_nonzero(a->x[i], d, a->dw->dB,
                                                   &first, &last, a->w, a->dw);
        } else {
            status = gsl_bspline_eval_nonzero(a->x[i], a->w->B,
                                             &first, &last, a->w);
        }
        if (status) error("Spline evaluation failed at row %d", i + 1);
        for (size_t j = first; j <= last; ++j)
            a->out[i * a->row_stride + j * a->col_stride] =
                d ? gsl_matrix_get(a->dw->dB, j - first, d)
                  : gsl_vector_get(a->w->B, j - first);
    }
    return R_NilValue;
}

/* Fill the final R matrix directly in column-major order. */
SEXP npiv_basis(SEXP x, SEXP degree, SEXP breaks, SEXP order,
                SEXP lo, SEXP hi, SEXP knots)
{
    int d = asInteger(degree), b = asInteger(breaks);
    if (!isReal(x) || !isReal(knots) || !isInteger(order) ||
        XLENGTH(x) > INT_MAX || XLENGTH(order) != XLENGTH(x) ||
        d < 1 || b < 2 || d > INT_MAX - b ||
        (XLENGTH(knots) && XLENGTH(knots) != b))
        error("Invalid spline dimensions");
    int n = length(x);
    double lower = asReal(lo), upper = asReal(hi);
    if (!R_FINITE(lower) || !R_FINITE(upper) || lower >= upper)
        error("Spline bounds must be finite and increasing");
    const double *v = XLENGTH(knots) ? REAL(knots) : NULL;
    if (v) for (int i = 0; i < b; ++i)
        if (!R_FINITE(v[i]) || (i && v[i] < v[i-1]))
            error("Spline knots must be finite and nondecreasing");
    SEXP ans = PROTECT(allocMatrix(REALSXP, n, b + d - 1));
    basis_job a = {n, d, b, REAL(x), v, INTEGER(order), lower, upper,
                   REAL(ans), 1, (size_t)n, NULL, NULL};
    R_ExecWithCleanup(fill_basis, &a, release_basis, &a);
    UNPROTECT(1);
    return ans;
}

/* Preserve the registered .C entry points and their row-major buffers. */
void gsl_bspline(double *x, int *n, int *d, int *b, double *lo, double *hi,
                 double *knots, int *custom, double *out)
{
    basis_job a = {*n, *d, *b, x, *custom ? knots : NULL, NULL, *lo, *hi,
                   out, (size_t)*b + *d - 1, 1, NULL, NULL};
    R_ExecWithCleanup(fill_basis, &a, release_basis, &a);
}

void gsl_bspline_deriv(double *x, int *n, int *d, int *b, int *order,
                       int *max_order, double *lo, double *hi, double *knots,
                       int *custom, double *out)
{
    (void)max_order;
    basis_job a = {*n, *d, *b, x, *custom ? knots : NULL, order, *lo, *hi,
                   out, (size_t)*b + *d - 1, 1, NULL, NULL};
    R_ExecWithCleanup(fill_basis, &a, release_basis, &a);
}
