/* Ported from rtkcore_df 3d5bae1daccf7416353b98a776ff7ed213c5f947: src/minv.cpp.
 * Equations and branch order retained; state is owned by core_context. */
#include "core_internal.h"
int core_minv(core_context *ctx, double xx[], double eps, int nsv) {
  int work[4000], i, j, k, l, m, r, iw, s, t, u, v;
  double w, wmax, pivot, api, w1, det;

  l = nsv;
  m = nsv;

  if (m < 2 || m > 500 || eps <= 0.0) { ctx->failed = 1; return 999; }
  w1 = 1.0;
  for (i = 0; i < m; i++) work[i] = i;
  for (k = 0; k < m; k++) {
    r = k;
    wmax = 0.0;
    for (i = k; i < m; i++) {
      w = fabs(xx[i * l + k]);
      if (w > wmax) {
        wmax = w;
        r = i;
      }
    }
    pivot = xx[r * l + k];
    api = fabs(pivot);
    if (!isfinite(api) || api <= eps) {
      det = w1;
      ctx->failed = 1; return 1;
    }
    w1 *= pivot;
    u = k * l;
    v = r * l;
    if (r != k) {
      w1 = -w1;
      iw = work[k];
      work[k] = work[r];
      work[r] = iw;
      for (j = 0; j < m; j++) {
        s = u + j;
        t = v + j;
        w = xx[s];
        xx[s] = xx[t];
        xx[t] = w;
      }
    }
    for (i = 0; i < m; i++) xx[u + i] /= pivot;
    for (i = 0; i < m; i++) {
      if (i != k) {
        v = i * l;
        s = v + k;
        w = xx[s];
        if (w != 0.0) {
          for (j = 0; j < m; j++)
            if (j != k) xx[v + j] -= w * xx[u + j];
          xx[s] = -w / pivot;
        }
      }
    }
    xx[u + k] = 1.0 / pivot;
  }
  for (i = 0; i < m; i++) {
    while (1) {
      k = work[i];
      if (k == i) break;
      iw = work[k];
      work[k] = work[i];
      work[i] = iw;
      for (j = 0; j < m; j++) {
        u = j * l;
        s = u + i;
        t = u + k;
        w = xx[s];
        xx[s] = xx[t];
        xx[t] = w;
      }
    }
  }
  det = w1;

  return (0);
}
