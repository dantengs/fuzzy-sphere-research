# Inverse-square-root finite-size sensitivity analysis

This directory compares the existing unweighted linear model

`X_N = X_infinity + a/N`

with the user-requested sensitivity model

`X_N = X_infinity + a/sqrt(N)`.

Both fits use the same N=6--10 points. Diagnostics include residuals, leave-one-out
prediction RMSE, the N=7--10 window shift, and leave-one-out intercept ranges. The
square-root model is not promoted to the preferred continuum extrapolation and the
resulting ranges are not statistical confidence intervals. The full-spectrum table is
limited to the 35 pre-unblinding headline tracks and retains their provisional ordinal
identity status.
