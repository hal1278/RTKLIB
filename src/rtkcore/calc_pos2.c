/* Ported from rtkcore_df 3d5bae1daccf7416353b98a776ff7ed213c5f947: src/calc_pos2.cpp.
 * Equations and branch order retained; state is owned by core_context. */
#include "core_internal.h"
void core_trans_coordinates(core_context *ctx, int);
void core_least_square(core_context *ctx, int, double[], int, int);
int core_minver(core_context *ctx, double[], double);

static const double cs = 299792458.0;
static const double myu = 3.986005e+14;
static const double omegae = 7.2921151467e-5;
static const double pi = 3.1415926535898;
static const double f = -4.442807633e-10;
static const double F1 = 1575420000.0;
static const double F2 = 1227600000.0;

void core_calc_pos2(core_context *ctx, int rcvn, int iter_main, int pos) {
  int i, j;
  int iter = 0;
  double init[7];
  double ref[3] = {0};

  init[0] = 0;
  init[1] = 0;
  init[2] = 0;

  init[3] = 0.0;
  init[4] = 0.0;
  init[5] = 0.0;
  init[6] = 0.0;
  ctx->LS_update[0] = 10;
  ctx->LS_update[1] = 10;
  ctx->LS_update[2] = 10;

  if (ctx->SATn[rcvn] >= ctx->MinSvNum) {
    while (iter < 10 &&
           (fabs(ctx->LS_update[0]) > 0.001 || fabs(ctx->LS_update[1]) > 0.001 ||
            fabs(ctx->LS_update[2]) > 0.001))

    {
      core_least_square(ctx, rcvn, init, iter, pos);
      iter = iter + 1;
    }
  } else {
    ((void)0);
  }

  const bool converged =
      isfinite(ctx->LS_update[0]) && isfinite(ctx->LS_update[1]) &&
      isfinite(ctx->LS_update[2]) && fabs(ctx->LS_update[0]) <= 0.001 &&
      fabs(ctx->LS_update[1]) <= 0.001 && fabs(ctx->LS_update[2]) <= 0.001;
  if (!converged) return;

  ctx->POSx[rcvn] = init[0];
  ctx->POSy[rcvn] = init[1];
  ctx->POSz[rcvn] = init[2];
  ctx->Clock[rcvn] = init[3];

  for (i = 0; i < ctx->SATn[rcvn]; i++) {
    j = ctx->SVn[rcvn][i];
    ctx->Pr1[rcvn][j] = ctx->Pr1[rcvn][j] - ctx->Clock[rcvn];
    ctx->Pr2[rcvn][j] = ctx->Pr2[rcvn][j] - ctx->Clock[rcvn];

    if (rcvn == 1) {
      ctx->Pr1ref[j] = ctx->Pr1[rcvn][j];
      ctx->Cp1ref[j] = ctx->Cp1[rcvn][j];
      ctx->Pr2ref[j] = ctx->Pr2[rcvn][j];
      ctx->Cp2ref[j] = ctx->Cp2[rcvn][j];
    }
  }

  double a, b, e, f, n, oldt, p, pi;
  double s[3], t[3];

  s[0] = ctx->POSx[rcvn];
  s[1] = ctx->POSy[rcvn];
  s[2] = ctx->POSz[rcvn];

  a = 6378137;
  pi = 3.1415926535898;
  f = 1 / 298.257223563;

  b = a * (1 - f);
  p = sqrt(s[0] * s[0] + s[1] * s[1]);
  e = f * (2 - f);
  t[0] = atan(s[2] / ((1 - e) * p));
  oldt = 1;
  t[2] = 0;

  while (fabs(t[2] - oldt) > 0.000001) {
    oldt = t[2];
    n = a / sqrt(1 - (e * sin(t[0]) * sin(t[0])));
    t[2] = p / cos(t[0]) - n;
    t[0] = atan((s[2] / p) / ((1 - e * n / (n + t[2]))));
  }
  t[1] = 2 * atan(s[1] / (s[0] + sqrt(s[0] * s[0] + s[1] * s[1])));

  t[0] = t[0] * 180 / pi;
  t[1] = t[1] * 180 / pi;

  double x, y;

  if (rcvn == 1 && ctx->POS == 1) {
    x = (t[0] - ctx->POSrcvlat[1]) * 111319.49;
    y = (t[1] - ctx->POSrcvlon[1]) * cos(t[0] * CORE_PI / 180.0) * 111319.49;

    ((void)0);

    for (i = 0; i < ctx->SATn[rcvn]; i++) {
      ((void)0);
    }
    ((void)0);

  }

  if (rcvn == 0 && ctx->POS == 2) {
    x = (t[0] - ctx->POSrcvlat[1]) * 111000;
    y = (t[1] - ctx->POSrcvlon[1]) * cos(t[0] * CORE_PI / 180.0) * 111000;

    ctx->DGPS_lat = x;
    ctx->DGPS_lon = y;
    ctx->DGPS_hgt = t[2];

    if (t[0] > -90 && t[0] < 90) {
      ctx->User_lat = t[0];
      ctx->User_lon = t[1];
      ctx->User_hgt = t[2];
      ctx->User_pos[0] = ctx->POSx[rcvn];
      ctx->User_pos[1] = ctx->POSy[rcvn];
      ctx->User_pos[2] = ctx->POSz[rcvn];
    }
  }

}
