/* Ported from rtkcore_df 3d5bae1daccf7416353b98a776ff7ed213c5f947: src/newton.cpp.
 * Equations and branch order retained; state is owned by core_context. */
#include "core_internal.h"
double core_newton(core_context *ctx, double mk, double e, int i) {
  double ek;
  double a1, a2, a3;
  double tol = 1.0e-15;
  int iter, lmax = 4;
  i = i;

  ek = 0.0;
  if (fabs(mk) > 0.0) {
    a1 = mk + e * sin(mk);
    iter = 1;
    while (iter <= lmax) {
      a2 = a1 - e * sin(a1) - mk;
      a3 = a1 - a2 / 2.0;
      a3 = 1.0 - e * cos(a3);
      ek = a1 - a2 / a3;
      a2 = a1 - ek;
      if (fabs(a2) < tol) {
        break;
      }
      ++iter;
      if (iter <= lmax) {
        a1 = ek;
      } else {
        (void)i;
      }
    }
  }
  return (ek);
}
