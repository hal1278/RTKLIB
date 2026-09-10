/* Ported from rtkcore_df 3d5bae1daccf7416353b98a776ff7ed213c5f947: src/calc_direction.cpp.
 * Equations and branch order retained; state is owned by core_context. */
#include "core_internal.h"
void core_calc_direction(core_context *ctx, int rcvn, int iter) {

  int i, k;
  double xpos1[PRN], ypos1[PRN], zpos1[PRN];
  double xpos2[PRN], ypos2[PRN], zpos2[PRN];
  double lat, lon;
  double kk = 0.5;
  double SVx2[RCVN][PRN] = {0}, SVy2[RCVN][PRN] = {0}, SVz2[RCVN][PRN] = {0};

  double a[6] = {0};

  if (rcvn == 1) {
    a[0] = ctx->POSrcvlat[rcvn];
    a[1] = ctx->POSrcvlon[rcvn];
    a[2] = ctx->Ref_pos[0][rcvn];
    a[3] = ctx->Ref_pos[1][rcvn];
    a[4] = ctx->Ref_pos[2][rcvn];
  } else {

    a[0] = ctx->POSrcvlat[rcvn];
    a[1] = ctx->POSrcvlon[rcvn];
    a[2] = ctx->Ref_pos[0][rcvn];
    a[3] = ctx->Ref_pos[1][rcvn];
    a[4] = ctx->Ref_pos[2][rcvn];
  }

  for (i = 0; i < ctx->SATn[rcvn]; i++) {
    k = ctx->SVn[rcvn][i];

    lat = (90 - a[0]) * 2.0 * CORE_PI / 360.0;
    lon = a[1] * 2.0 * CORE_PI / 360.0;

    xpos1[k] =
        cos(lon) * (ctx->SVx[rcvn][k] - a[2]) + sin(lon) * (ctx->SVy[rcvn][k] - a[3]);
    ypos1[k] =
        -sin(lon) * (ctx->SVx[rcvn][k] - a[2]) + cos(lon) * (ctx->SVy[rcvn][k] - a[3]);
    zpos1[k] = ctx->SVz[rcvn][k] - a[4];

    xpos2[k] = cos(lat) * xpos1[k] - sin(lat) * zpos1[k];
    ypos2[k] = ypos1[k];
    zpos2[k] = sin(lat) * xpos1[k] + cos(lat) * zpos1[k];

    SVx2[rcvn][k] = cos(kk * CORE_PI) * xpos2[k] + sin(kk * CORE_PI) * ypos2[k];
    SVy2[rcvn][k] = -sin(kk * CORE_PI) * xpos2[k] + cos(kk * CORE_PI) * ypos2[k];
    SVz2[rcvn][k] = zpos2[k];

  }

  double root;
  for (k = 0; k < PRN; k++) {
    ctx->Elevation[rcvn][k] = 0;
    ctx->Azimuth[rcvn][k] = 0;
  }

  for (i = 0; i < ctx->SATn[rcvn]; i++) {
    k = ctx->SVn[rcvn][i];

    root = sqrt(SVx2[rcvn][k] * SVx2[rcvn][k] + SVy2[rcvn][k] * SVy2[rcvn][k]);
    ctx->Elevation[rcvn][k] = atan(SVz2[rcvn][k] / root);
    ctx->Elevation[rcvn][k] = 360.0 * ctx->Elevation[rcvn][k] / 2.0 / CORE_PI;

    if (SVx2[rcvn][k] >= 0 && SVy2[rcvn][k] >= 0) {
      ctx->Azimuth[rcvn][k] = atan(SVx2[rcvn][k] / SVy2[rcvn][k]);
      ctx->Azimuth[rcvn][k] = 180.0 * ctx->Azimuth[rcvn][k] / CORE_PI;
    }

    if (SVx2[rcvn][k] >= 0 && SVy2[rcvn][k] <= 0) {
      ctx->Azimuth[rcvn][k] = CORE_PI + atan(SVx2[rcvn][k] / SVy2[rcvn][k]);
      ctx->Azimuth[rcvn][k] = 180.0 * ctx->Azimuth[rcvn][k] / CORE_PI;
    }

    if (SVx2[rcvn][k] <= 0 && SVy2[rcvn][k] <= 0) {
      ctx->Azimuth[rcvn][k] = CORE_PI + atan(SVx2[rcvn][k] / SVy2[rcvn][k]);
      ctx->Azimuth[rcvn][k] = 180.0 * ctx->Azimuth[rcvn][k] / CORE_PI;
    }

    if (SVx2[rcvn][k] <= 0 && SVy2[rcvn][k] >= 0) {
      ctx->Azimuth[rcvn][k] = 2.0 * CORE_PI + atan(SVx2[rcvn][k] / SVy2[rcvn][k]);
      ctx->Azimuth[rcvn][k] = 180.0 * ctx->Azimuth[rcvn][k] / CORE_PI;
    }
  }

  for (i = 0; i < ctx->SATn[rcvn]; i++) {
    ctx->prn = ctx->SVn[rcvn][i];
    if (ctx->Cflag == 0) {
      if (ctx->prn >= PRN_MIN_C && ctx->prn <= PRN_MAX_C) ctx->Elevation[rcvn][ctx->prn] = 0.0;
    }
    if (ctx->Rflag == 0) {
      if (ctx->prn >= PRN_MIN_R) ctx->Elevation[rcvn][ctx->prn] = 0.0;
    }
    if (ctx->Gflag == 0) {
      if (ctx->prn <= PRN_MAX_G) ctx->Elevation[rcvn][ctx->prn] = 0.0;
    }
    if (ctx->Jflag == 0) {
      if (ctx->prn >= PRN_MIN_J && ctx->prn <= PRN_MAX_GJ) ctx->Elevation[rcvn][ctx->prn] = 0.0;
    }
    if (ctx->Eflag == 0) {
      if (ctx->prn >= PRN_MIN_E && ctx->prn <= PRN_MAX_E) ctx->Elevation[rcvn][ctx->prn] = 0.0;
    }
  }
}
