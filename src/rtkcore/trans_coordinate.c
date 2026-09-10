/* Ported from rtkcore_df 3d5bae1daccf7416353b98a776ff7ed213c5f947: src/trans_coordinate.cpp.
 * Equations and branch order retained; state is owned by core_context. */
#include "core_internal.h"
void core_trans_coordinates(core_context *ctx, int rcvn) {
  double a, b, f, n, pi;
  double rcv_pos[3];
  pi = 3.14159265359;
  a = 6378137.0;
  f = 1 / 298.257223563;
  b = a * (1 - f);
  n = a * a /
      sqrt(a * a * cos(ctx->POSrcvlat[rcvn] * pi / 180) *
               cos(ctx->POSrcvlat[rcvn] * pi / 180) +
           b * b * sin(ctx->POSrcvlat[rcvn] * pi / 180) *
               sin(ctx->POSrcvlat[rcvn] * pi / 180));

  rcv_pos[0] = (n + ctx->POSrcvhgt[rcvn] + ctx->POSrcvund[rcvn]) *
               cos(ctx->POSrcvlat[rcvn] * pi / 180) *
               cos(ctx->POSrcvlon[rcvn] * pi / 180);
  rcv_pos[1] = (n + ctx->POSrcvhgt[rcvn] + ctx->POSrcvund[rcvn]) *
               cos(ctx->POSrcvlat[rcvn] * pi / 180) *
               sin(ctx->POSrcvlon[rcvn] * pi / 180);
  rcv_pos[2] = (n * b * b / a / a + ctx->POSrcvhgt[rcvn] + ctx->POSrcvund[rcvn]) *
               sin(ctx->POSrcvlat[rcvn] * pi / 180);
}
