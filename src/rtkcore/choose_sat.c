/* Ported from rtkcore_df 3d5bae1daccf7416353b98a776ff7ed213c5f947: src/choose_sat.cpp.
 * Equations and branch order retained; state is owned by core_context. */
#include "core_internal.h"
void core_choose_sat(core_context *ctx, int rcvn, int iter) {
  int i, j, k, stock_sat[PRN], sat = 0, prn, stock[PRN] = {0};

  if (rcvn == 1) {
    for (i = 0; i < ctx->SATn[rcvn]; i++) {
      prn = ctx->SVn[rcvn][i];
      if (ctx->Elevation[rcvn][prn] <= ctx->Elevation_mask1 ||
          ctx->Cn1[rcvn][prn] <= ctx->Threshold_cn ||

          fabs(ctx->Pr1[rcvn][prn]) <= 1.0 ||
          fabs(ctx->Cp1[rcvn][prn]) <= 1.0 ||

          ctx->LLI[rcvn][prn] >=
              2 ||

          ctx->SVpos_flag[rcvn][prn] == 0 ||
          ctx->Ephe.health[prn] > 0.9)
        i = i;
      else {
        stock_sat[sat] = ctx->SVn[rcvn][i];
        sat++;

        if (prn >= PRN_MIN_R && prn <= PRN_MAX_R) ctx->Glo_Num++;
        if (prn >= PRN_MIN_C && prn <= PRN_MAX_C) ctx->Bei_Num++;
        if (prn >= PRN_MIN_G && prn <= PRN_MAX_GJ) ctx->Gps_Num++;
        if (prn >= PRN_MIN_E && prn <= PRN_MAX_E) ctx->Gal_Num++;
      }
    }
    for (i = 0; i < sat; i++) {
      ctx->SVn[rcvn][i] = stock_sat[i];
    }
    ctx->SATn[rcvn] = sat;
  }

  sat = 0;

  if (rcvn == 0) {
    for (i = 0; i < ctx->SATn[rcvn]; i++) {
      prn = ctx->SVn[rcvn][i];

      if (fabs(ctx->Cp1[rcvn][prn]) > 1.0) ctx->CountLLI[prn] = 1;

      if (ctx->Elevation[rcvn][prn] <= ctx->Elevation_mask1 ||

          ctx->Cn1[rcvn][prn] <= ctx->Threshold_cn ||

          ctx->Reject_cn[rcvn][prn] == 1 ||
          fabs(ctx->Pr1[rcvn][prn]) <= 1.0 ||

          fabs(ctx->Cp1[rcvn][prn]) <= 1.0 ||

          ctx->LLI[rcvn][prn] >= 2 ||

          ctx->CountLLI[prn] < 0.5 ||
          prn == ctx->Skip_prn ||

          prn > 1000) {
        i = i;
      } else {
        stock_sat[sat] = ctx->SVn[rcvn][i];
        sat++;
      }
    }
    for (i = 0; i < sat; i++) {
      ctx->SVn[rcvn][i] = stock_sat[i];
    }
    ctx->SATn[rcvn] = sat;
  }

  if (rcvn == 0) {
    k = 0;
    for (i = 0; i < ctx->SATn[1]; i++) {
      for (j = 0; j < ctx->SATn[0]; j++) {
        if (ctx->SVn[1][i] == ctx->SVn[0][j]) {
          stock_sat[k++] = ctx->SVn[0][j];
          prn = ctx->SVn[0][j];

          if (prn >= PRN_MIN_R && prn <= PRN_MAX_R) ctx->Glo_Num++;
          if (prn >= PRN_MIN_C && prn <= PRN_MAX_C) ctx->Bei_Num++;
          if (prn >= PRN_MIN_G && prn <= PRN_MAX_GJ) ctx->Gps_Num++;
          if (prn >= PRN_MIN_E && prn <= PRN_MAX_E) ctx->Gal_Num++;
        }
      }
    }
    for (i = 0; i < k; i++) {
      ctx->SVn[0][i] = stock_sat[i];

    }
    ctx->SATn[0] = k;
  }

  if (rcvn == 1) {
    ctx->MinSvNum = 3;
    for (i = 0; i < 5; i++) ctx->Systemflag[i] = 0;

    for (i = 0; i < ctx->SATn[rcvn]; i++) {
      prn = ctx->SVn[rcvn][i];
      if (prn <= PRN_MAX_GJ)
        ctx->Systemflag[0] = 1;
      else if (prn >= PRN_MIN_E && prn <= PRN_MAX_E)
        ctx->Systemflag[4] = 1;
      else if (prn >= PRN_MIN_C && prn <= PRN_MAX_C)
        ctx->Systemflag[3] = 1;
      else if (prn >= PRN_MIN_R && prn <= PRN_MAX_R)
        ctx->Systemflag[2] = 1;
    }
    for (i = 0; i < 5; i++) ctx->MinSvNum += ctx->Systemflag[i];
  }

  if (rcvn == 0) {
    ctx->MinSvNum = 3;
    for (i = 0; i < 5; i++) ctx->Systemflag[i] = 0;

    for (i = 0; i < ctx->SATn[rcvn]; i++) {
      prn = ctx->SVn[rcvn][i];
      if (prn <= PRN_MAX_GJ)
        ctx->Systemflag[0] = 1;
      else if (prn >= PRN_MIN_E && prn <= PRN_MAX_E)
        ctx->Systemflag[4] = 1;
      else if (prn >= PRN_MIN_C && prn <= PRN_MAX_C)
        ctx->Systemflag[3] = 1;
      else if (prn >= PRN_MIN_R && prn <= PRN_MAX_R)
        ctx->Systemflag[2] = 1;
    }
    for (i = 0; i < 5; i++) ctx->MinSvNum += ctx->Systemflag[i];
  }
}
