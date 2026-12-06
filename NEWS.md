# npiv 0.1.4

* Formula fits accept the original data frame or structural predictors alone
  in predict(). Predictions reuse the fitted coefficients.
* npiv_choose_J() accepts a two-part formula and returns a printable
  npiv_selection list. Existing selector fields remain available.
* Model summaries use short lines and a compact table.
* Sieve selection stops at the first relevant crossing and uses symmetric
  Gram decompositions and singular values only for instrument strength.
  Independent fallbacks handle failed decompositions.
* Fits share spline bases and candidate calculations. Multiplier draws run
  in bounded blocks. Small coefficient blocks can be reused for bands.
  Native spline evaluation fills R matrices directly and releases workspace.
  Equivalent matrix products may differ at floating-point precision.
* These changes retain the statistical procedure and nominal band targets.
  Finite-sample simultaneous coverage can be poor, particularly for derivatives.
