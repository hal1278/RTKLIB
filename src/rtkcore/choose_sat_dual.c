/* Ported from rtkcore_df 3d5bae1daccf7416353b98a776ff7ed213c5f947: src/choose_sat_dual.cpp.
 * Equations and branch order retained; state is owned by core_context. */
#include "core_internal.h"
void core_choose_sat_dual(core_context *ctx, int rcvn, int iter) {
  int i, j, k, stock_sat[PRN], sat = 0, prn, stock[PRN] = {0};

  if (rcvn == 1) {
    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (ctx->Elevation[rcvn][prn] <= ctx->Elevation_mask1 ||
          ctx->Cn1[rcvn][prn] <= ctx->Threshold_cn ||
          ctx->Cn2[rcvn][prn] <= ctx->Threshold_cn ||
          ctx->Reject_cn[rcvn][prn] == 1 ||
          fabs(ctx->Pr1[rcvn][prn]) <= 1.0 ||
          fabs(ctx->Cp1[rcvn][prn]) <= 1.0 ||
          ctx->LLI[rcvn][prn] >=
              2 ||
          fabs(ctx->Pr2[rcvn][prn]) <= 1.0 ||
          fabs(ctx->Cp2[rcvn][prn]) <= 1.0 ||
          ctx->LLI2[rcvn][prn] >=
              2 ||
          ctx->SVpos_flag[rcvn][prn] == 0 ||
          ctx->Ephe.health[prn] > 0.9)
        i = i;
      else {
        stock_sat[sat] = ctx->SVndual[rcvn][i];
        sat++;
      }
    }
    for (i = 0; i < sat; i++) {
      ctx->SVndual[rcvn][i] = stock_sat[i];
    }
    ctx->SATndual[rcvn] = sat;
  }

  sat = 0;

  if (rcvn == 0) {
    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];

      if (fabs(ctx->Cp1[rcvn][prn]) > 1.0 && fabs(ctx->Cp2[rcvn][prn]) > 1.0)
        ctx->CountLLI[prn] = 1;

      if (ctx->Elevation[rcvn][prn] <= ctx->Elevation_mask1 ||
          ctx->Cn1[rcvn][prn] <= ctx->Threshold_cn ||
          ctx->Cn2[rcvn][prn] <= ctx->Threshold_cn ||
          ctx->Reject_cn[rcvn][prn] == 1 ||
          fabs(ctx->Pr1[rcvn][prn]) <= 1.0 ||
          fabs(ctx->Cp1[rcvn][prn]) <= 1.0 ||

          fabs(ctx->Pr2[rcvn][prn]) <= 1.0 ||
          fabs(ctx->Cp2[rcvn][prn]) <= 1.0 ||

          ctx->CountLLI[prn] < 0.5 || prn == ctx->Skip_prn ||
          prn > 1000)
        i = i;
      else {
        stock_sat[sat] = ctx->SVndual[rcvn][i];
        sat++;
      }
    }
    for (i = 0; i < sat; i++) {
      ctx->SVndual[rcvn][i] = stock_sat[i];
    }
    ctx->SATndual[rcvn] = sat;
  }

  if (rcvn == 0) {
    k = 0;
    for (i = 0; i < ctx->SATndual[1]; i++) {
      for (j = 0; j < ctx->SATndual[0]; j++) {
        if (ctx->SVndual[1][i] == ctx->SVndual[0][j]) {
          stock_sat[k++] = ctx->SVndual[0][j];
          prn = ctx->SVndual[0][j];

          if (prn >= PRN_MIN_R && prn <= PRN_MAX_R) ctx->Glodual_Num++;
          if (prn >= PRN_MIN_C && prn <= PRN_MAX_C) ctx->Beidual_Num++;
          if (prn >= PRN_MIN_G && prn <= PRN_MAX_GJ) ctx->Gpsdual_Num++;
          if (prn >= PRN_MIN_E && prn <= PRN_MAX_E) ctx->Galdual_Num++;
        }
      }
    }
    for (i = 0; i < k; i++) {
      ctx->SVndual[0][i] = stock_sat[i];

    }
    ctx->SATndual[0] = k;
  }

}
