#include <R.h>
#include <Rinternals.h>
#include <math.h>

/* Reduce each contiguous bootstrap column without allocating a scaled
   matrix, its absolute value, or its transpose. */
SEXP npiv_column_sup(SEXP z, SEXP se)
{
    if (!isReal(z) || !isMatrix(z) || !isReal(se) || XLENGTH(se) != nrows(z))
        error("Invalid bootstrap matrix or standard errors");
    int n = nrows(z), b = ncols(z);
    SEXP out = PROTECT(allocVector(REALSXP, b));
    const double *p = REAL(z), *s = REAL(se);
    for (int j = 0; j < b; ++j) {
        double high = 0;
        for (int i = 0; i < n; ++i) {
            double value = fabs(*p++ / s[i]);
            if (!R_FINITE(value)) error("Non-finite bootstrap statistic");
            if (value > high) high = value;
        }
        REAL(out)[j] = high;
    }
    UNPROTECT(1);
    return out;
}
