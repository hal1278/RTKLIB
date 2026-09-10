/* Ported from rtkcore_df 3d5bae1daccf7416353b98a776ff7ed213c5f947: src/calc_pos.cpp.
 * Equations and branch order retained; state is owned by core_context. */
#include "core_internal.h"
void core_trans_coordinates(core_context *ctx, int);
void core_least_square(core_context *ctx, int, double[], int, int);

static const double cs = 299792458.0;
static const double myu = 3.986005e+14;
static const double omegae = 7.2921151467e-5;
static const double pi = 3.1415926535898;
static const double f = -4.442807633e-10;
static const double F1 = 1575420000.0;
static const double F2 = 1227600000.0;
static const double B1 = 1561098000.0;
static const double B2 = 1207140000.0;
static const double E1 = 1575420000.0;
static const double E5B = 1207140000.0;

void core_calc_pos(core_context *ctx, int rcvn, int iter_main, int pos) {
  int i, j;
  int iter = 0;
  ;
  double init[7];
  double ref[3] = {0};
  ;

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
  ctx->Clock5[rcvn] = init[4];
  ctx->Clock6[rcvn] = init[5];
  ctx->Clock7[rcvn] = init[6];
  ctx->Clock_ext[rcvn] = ctx->Clock[rcvn];

  if (rcvn == 0 && (ctx->Clock[rcvn] - ctx->calc_pos_calc_pos_pre_clock) < 20 &&
      (ctx->Clock[rcvn] - ctx->calc_pos_calc_pos_pre_clock) > 10)
    ((void)0);

  for (i = 0; i < ctx->SATn[rcvn]; i++) {
    j = ctx->SVn[rcvn][i];

    ctx->Pr1[rcvn][j] = ctx->Pr1[rcvn][j] - ctx->Clock[rcvn];
    ctx->Pr2[rcvn][j] = ctx->Pr2[rcvn][j] - ctx->Clock[rcvn];

    if (rcvn == 0 && ctx->Partial_flag == 0) {
      if (j <= PRN_MAX_C) {
        ctx->Pr1[1][j] = ctx->Pr1ref[j] - cs * (ctx->DGPSTIME - ctx->GPSTIME) * ctx->Ephe.af1[j];
        ctx->Pr2[1][j] = ctx->Pr2ref[j] - cs * (ctx->DGPSTIME - ctx->GPSTIME) * ctx->Ephe.af1[j];
      }
      if (j >= PRN_MIN_R && j <= PRN_MAX_R) {
        ctx->Pr1[1][j] = ctx->Pr1ref[j] - cs * (ctx->DGPSTIME - ctx->GPSTIME) * ctx->Ephe.GammaN[j];
        ctx->Pr2[1][j] = ctx->Pr2ref[j] - cs * (ctx->DGPSTIME - ctx->GPSTIME) * ctx->Ephe.GammaN[j];
      }

      if (j >= PRN_MIN_G && j <= PRN_MAX_GJ) {
        ctx->Cp1[1][j] =
            ctx->Cp1ref[j] - cs * (ctx->DGPSTIME - ctx->GPSTIME) * (ctx->Ephe.af1[j] * F1 / cs);
        ctx->Cp2[1][j] =
            ctx->Cp2ref[j] - cs * (ctx->DGPSTIME - ctx->GPSTIME) * (ctx->Ephe.af1[j] * F2 / cs);
      }
      if (j >= PRN_MIN_E && j <= PRN_MAX_E) {
        ctx->Cp1[1][j] =
            ctx->Cp1ref[j] - cs * (ctx->DGPSTIME - ctx->GPSTIME) * (ctx->Ephe.af1[j] * E1 / cs);
        ctx->Cp2[1][j] =
            ctx->Cp2ref[j] - cs * (ctx->DGPSTIME - ctx->GPSTIME) * (ctx->Ephe.af1[j] * E5B / cs);
      }
      if (j >= PRN_MIN_C && j <= PRN_MAX_C) {
        ctx->Cp1[1][j] =
            ctx->Cp1ref[j] - cs * (ctx->DGPSTIME - ctx->GPSTIME) * (ctx->Ephe.af1[j] * B1 / cs);
        ctx->Cp2[1][j] =
            ctx->Cp2ref[j] - cs * (ctx->DGPSTIME - ctx->GPSTIME) * (ctx->Ephe.af1[j] * B2 / cs);
      }
      if (j >= PRN_MIN_R && j <= PRN_MAX_R) {
        ctx->Cp1[1][j] = ctx->Cp1ref[j] -
                    cs * (ctx->DGPSTIME - ctx->GPSTIME) * (ctx->Ephe.GammaN[j] * ctx->GF1[j] / cs);
        ctx->Cp2[1][j] = ctx->Cp2ref[j] -
                    cs * (ctx->DGPSTIME - ctx->GPSTIME) * (ctx->Ephe.GammaN[j] * ctx->GF2[j] / cs);
      }
    }

    if (j >= PRN_MIN_R && j <= PRN_MAX_R && rcvn == 1 && ctx->POS == 1) {
      ctx->Cp1[rcvn][j] = ctx->Cp1[rcvn][j] - ctx->Clock[rcvn] / (cs / ctx->GF1[j]);
      ctx->Cp2[rcvn][j] = ctx->Cp2[rcvn][j] - ctx->Clock[rcvn] / (cs / ctx->GF2[j]);
    }
    if (j >= PRN_MIN_R && j <= PRN_MAX_R && rcvn == 0 && ctx->POS == 2) {
      ctx->Cp1[rcvn][j] = ctx->Cp1[rcvn][j] - ctx->Clock[rcvn] / (cs / ctx->GF1[j]);
      ctx->Cp2[rcvn][j] = ctx->Cp2[rcvn][j] - ctx->Clock[rcvn] / (cs / ctx->GF2[j]);
    }
  }

  if (rcvn == 1) ctx->GPSTIME = ctx->GPSTIME - ctx->Clock[rcvn] / cs;
  if (rcvn == 0) ctx->DGPSTIME = ctx->DGPSTIME - ctx->Clock[rcvn] / cs;

  if (rcvn == 0) ctx->calc_pos_calc_pos_pre_clock = ctx->Clock[rcvn];
}
