/* Ported from rtkcore_df 3d5bae1daccf7416353b98a776ff7ed213c5f947: src/calc_velocity.cpp.
 * Equations and branch order retained; state is owned by core_context. */
#include "core_internal.h"
static const double pi = 3.1415926535898;
static const double cs = 299792458.0;
static const double F1 = 1575420000.0;
static const double B1 = 1561098000.0;

int core_minv(core_context *ctx, double[], double, int);

void core_calc_velocity(core_context *ctx, int rcvn) {
  double interval = ctx->Interval;
  int i, jj;
  int k = 0;
  int sv_v[128] = {0}, sat_v = 0;
  double r2[PRN], r3[PRN], a[PRN] = {0.0}, b[PRN] = {0.0}, c[PRN] = {0.0};
  double vec1[PRN], vec2[PRN], vec3[PRN];
  double aa[PRN], bb[PRN], cc[PRN], dd[PRN];
  double a4[16] = {0}, zz[16] = {0};
  double dP[64], dX[64], dY[64], dZ[64], DP[64];
  double x, y, z, v[4] = {0}, b3[256];
  ;
  double max = 0, max2 = 0;

  for (jj = 1; jj <= 4; jj++) {

    for (i = 0; i < ctx->SATn[rcvn]; i++) {
      ctx->prn = ctx->SVn[rcvn][i];

      r2[i] =
          sqrt((ctx->SVx[rcvn][ctx->prn] - ctx->POSx[rcvn]) * (ctx->SVx[rcvn][ctx->prn] - ctx->POSx[rcvn]) +
               (ctx->SVy[rcvn][ctx->prn] - ctx->POSy[rcvn]) * (ctx->SVy[rcvn][ctx->prn] - ctx->POSy[rcvn]) +
               (ctx->SVz[rcvn][ctx->prn] - ctx->POSz[rcvn]) * (ctx->SVz[rcvn][ctx->prn] - ctx->POSz[rcvn]));

      r3[i] = core_spp_l1_ca_code_observation_m(ctx, ctx->prn, ctx->Pr1[rcvn][ctx->prn]) +
              ctx->SV_corrtime[rcvn][ctx->prn] - ctx->Iono[rcvn][ctx->prn] - ctx->Tropo[rcvn][ctx->prn] -
              r2[i];

      if (rcvn == 0)
        r3[i] =
            ctx->Pr1[rcvn][ctx->prn] + ctx->SV_corrtime[rcvn][ctx->prn] + ctx->Correction[ctx->prn] - r2[i];

      a[i] = -(ctx->SVx[rcvn][ctx->prn] - ctx->POSx[rcvn]) / r2[i];
      b[i] = -(ctx->SVy[rcvn][ctx->prn] - ctx->POSy[rcvn]) / r2[i];
      c[i] = -(ctx->SVz[rcvn][ctx->prn] - ctx->POSz[rcvn]) / r2[i];

      vec1[ctx->prn] = a[i];
      vec2[ctx->prn] = b[i];
      vec3[ctx->prn] = c[i];

      aa[i] = a[i] / ctx->SV_omomi[rcvn][ctx->prn];
      bb[i] = b[i] / ctx->SV_omomi[rcvn][ctx->prn];
      cc[i] = c[i] / ctx->SV_omomi[rcvn][ctx->prn];
      dd[i] = 1 / ctx->SV_omomi[rcvn][ctx->prn];
    }
    for (i = 0; i < 16; i++) {
      a4[i] = 0.0;
    }

    for (i = 0; i < ctx->SATn[rcvn]; i++) {
      a4[0] += a[i] * a[i];
      a4[1] += a[i] * b[i];
      a4[2] += a[i] * c[i];
      a4[3] += a[i];
      a4[4] += b[i] * a[i];
      a4[5] += b[i] * b[i];
      a4[6] += b[i] * c[i];
      a4[7] += b[i];
      a4[8] += c[i] * a[i];
      a4[9] += c[i] * b[i];
      a4[10] += c[i] * c[i];
      a4[11] += c[i];
      a4[12] += a[i];
      a4[13] += b[i];
      a4[14] += c[i];
      a4[15] += 1;
    }

    double eps = 1.0e-25;
    for (i = 0; i <= 15; i++) zz[i] = a4[i];
    if (core_minv(ctx, zz, eps, 4)) { return; }
  }

  for (i = 0; i < ctx->SATn[rcvn]; i++) {
    ctx->prn = ctx->SVn[rcvn][i];

    dP[i] = -1.0 * ctx->Dp1[rcvn][ctx->prn] * cs / F1;
    if (ctx->prn >= PRN_MIN_R) dP[i] = -1.0 * ctx->Dp1[rcvn][ctx->prn] * cs / ctx->GF1[ctx->prn];
    if (ctx->prn >= PRN_MIN_C && ctx->prn <= PRN_MAX_C)
      dP[i] = -1.0 * ctx->Dp1[rcvn][ctx->prn] * cs / B1;
    if (ctx->prn >= PRN_MIN_E && ctx->prn <= PRN_MAX_E)
      dP[i] = -1.0 * (ctx->Dp1[rcvn][ctx->prn]) * cs / F1;

    dX[i] = (ctx->SVx_next[rcvn][ctx->prn] - ctx->SVx_prev[rcvn][ctx->prn]) / (interval * 2.0);
    dY[i] = (ctx->SVy_next[rcvn][ctx->prn] - ctx->SVy_prev[rcvn][ctx->prn]) / (interval * 2.0);
    dZ[i] = (ctx->SVz_next[rcvn][ctx->prn] - ctx->SVz_prev[rcvn][ctx->prn]) / (interval * 2.0);

    DP[i] =
        dP[i] - (-dX[i] * vec1[ctx->prn] - dY[i] * vec2[ctx->prn] - dZ[i] * vec3[ctx->prn]);

    b3[i] = zz[0] * vec1[ctx->prn] + zz[1] * vec2[ctx->prn] + zz[2] * vec3[ctx->prn] + zz[3];
    b3[i + ctx->SATn[rcvn]] =
        zz[4] * vec1[ctx->prn] + zz[5] * vec2[ctx->prn] + zz[6] * vec3[ctx->prn] + zz[7];
    b3[i + ctx->SATn[rcvn] * 2] =
        zz[8] * vec1[ctx->prn] + zz[9] * vec2[ctx->prn] + zz[10] * vec3[ctx->prn] + zz[11];
    b3[i + ctx->SATn[rcvn] * 3] =
        zz[12] * vec1[ctx->prn] + zz[13] * vec2[ctx->prn] + zz[14] * vec3[ctx->prn] + zz[15];

    v[0] += b3[i] * DP[i];
    v[1] += b3[i + ctx->SATn[rcvn]] * DP[i];
    v[2] += b3[i + ctx->SATn[rcvn] * 2] * DP[i];
    v[3] += b3[i + ctx->SATn[rcvn] * 3] * DP[i];
  }

  double doppler_calculated, doppler_measured, doppler_residual;

  for (i = 0; i < ctx->SATn[rcvn]; i++) {
    ctx->prn = ctx->SVn[rcvn][i];
    double delta_t = 0.2;

    double v_s_x = (ctx->SVx_next[rcvn][ctx->prn] - ctx->SVx_prev[rcvn][ctx->prn]) / (2 * delta_t);
    double v_s_y = (ctx->SVy_next[rcvn][ctx->prn] - ctx->SVy_prev[rcvn][ctx->prn]) / (2 * delta_t);
    double v_s_z = (ctx->SVz_next[rcvn][ctx->prn] - ctx->SVz_prev[rcvn][ctx->prn]) / (2 * delta_t);

    double v_r_x = v[0];
    double v_r_y = v[1];
    double v_r_z = v[2];

    if (ctx->prn <= PRN_MAX_E) {
      doppler_calculated =
          (F1 / cs) * ((v_s_x - v_r_x) * a[i] + (v_s_y - v_r_y) * b[i] +
                       (v_s_z - v_r_z) * c[i]);
      doppler_measured = ctx->Dp1[rcvn][ctx->prn];
      doppler_residual = doppler_measured - doppler_calculated;
    }
    if (ctx->prn >= PRN_MIN_C && ctx->prn <= PRN_MAX_C) {
      doppler_calculated =
          (B1 / cs) * ((v_s_x - v_r_x) * a[i] + (v_s_y - v_r_y) * b[i] +
                       (v_s_z - v_r_z) * c[i]);
      doppler_measured = ctx->Dp1[rcvn][ctx->prn];
      doppler_residual = doppler_measured - doppler_calculated;
    }
    if (ctx->prn >= PRN_MIN_R) {
      doppler_calculated =
          (ctx->GF1[ctx->prn] / cs) * ((v_s_x - v_r_x) * a[i] + (v_s_y - v_r_y) * b[i] +
                             (v_s_z - v_r_z) * c[i]);
      doppler_measured = ctx->Dp1[rcvn][ctx->prn];
      doppler_residual = doppler_measured - doppler_calculated;
    }

    if (ctx->prn <= PRN_MAX_E)
      ctx->Residual_dp[ctx->prn] =
          doppler_residual + v[3] * F1 / cs;
    if (ctx->prn >= PRN_MIN_C && ctx->prn <= PRN_MAX_C)
      ctx->Residual_dp[ctx->prn] =
          doppler_residual + v[3] * B1 / cs;
    if (ctx->prn >= PRN_MIN_R)
      ctx->Residual_dp[ctx->prn] = doppler_residual +
                         v[3] * ctx->GF1[ctx->prn] / cs;
  }

  int max_num, max_num2;
  for (i = 0; i < ctx->SATn[rcvn]; i++) {
    if (fabs(ctx->Residual_dp[ctx->SVn[rcvn][i]]) > max) {
      max = fabs(ctx->Residual_dp[ctx->SVn[rcvn][i]]);
      max_num = i;
    } else {
      if (fabs(ctx->Residual_dp[ctx->SVn[rcvn][i]]) > max2 &&
          fabs(ctx->Residual_dp[ctx->SVn[rcvn][i]]) < max) {
        max2 = fabs(ctx->Residual[i]);
        max_num2 = i;
      }
    }
  }

  i = i;

  double s[3] = {0}, t[3] = {0}, rad, f, pi, p, e, oldt, n;

  s[0] = ctx->Ref_pos[0][1] + v[0];
  s[1] = ctx->Ref_pos[1][1] + v[1];
  s[2] = ctx->Ref_pos[2][1] + v[2];

  rad = 6378137;
  pi = 3.1415926535898;
  f = 1 / 298.257223563;

  p = sqrt(s[0] * s[0] + s[1] * s[1]);
  e = f * (2 - f);
  t[0] = atan(s[2] / ((1 - e) * p));
  oldt = 1;
  t[2] = 0;
  while (fabs(t[2] - oldt) > 0.000001) {
    oldt = t[2];
    n = rad / sqrt(1 - (e * sin(t[0]) * sin(t[0])));
    t[2] = p / cos(t[0]) - n;
    t[0] = atan((s[2] / p) / ((1 - e * n / (n + t[2]))));
  }
  t[1] = 2 * atan(s[1] / (s[0] + sqrt(s[0] * s[0] + s[1] * s[1])));

  t[0] = t[0] * 180 / pi;
  t[1] = t[1] * 180 / pi;

  double aaa, bbb;
  aaa = ctx->POSrcvlat[1];
  bbb = ctx->POSrcvlon[1];
  x = (t[0] - aaa) * 111000;
  y = (t[1] - bbb) * cos(t[0] * pi / 180.0) * 111000;
  z = t[2] - ctx->POSrcvhgt[1];

  double direction = 0, ttt = 0;

  if (y <= 0 && x >= 0)
    direction = atan(-1.0 * x / y) + 1.5 * pi;
  else if (y <= 0 && x <= 0)
    direction = atan(y / (x)) + pi;
  else if (y >= 0 && x <= 0)
    direction = atan(x / (-1.0 * y)) + pi / 2.0;
  else if (y >= 0 && x >= 0)
    direction = atan(y / x);
  else
    ((void)0);
  double vel_ms = 0;

  if (ctx->SATn[rcvn] >= 5 && ctx->HDOP <= 10.0) {
    ctx->Vel[0] = v[0];
    ctx->Vel[1] = v[1];
    ctx->Vel[2] = v[2];

    if (fabs(z) > 5.0) {
      x = ctx->calc_velocity_calc_velocity_pre_x;
      y = ctx->calc_velocity_calc_velocity_pre_y;
      z = ctx->calc_velocity_calc_velocity_pre_z;
      ctx->Vel[0] = ctx->calc_velocity_calc_velocity_prex;
      ctx->Vel[1] = ctx->calc_velocity_calc_velocity_prey;
      ctx->Vel[2] = ctx->calc_velocity_calc_velocity_prez;
    }

    ctx->Vel_lat = x;
    ctx->Vel_lon = y;
    ctx->Vel_hgt = z;

    ctx->Vel_flag = 1;

    ctx->calc_velocity_calc_velocity_pre_x = x;
    ctx->calc_velocity_calc_velocity_pre_y = y;
    ctx->calc_velocity_calc_velocity_pre_z = z;

    ctx->calc_velocity_calc_velocity_prex = ctx->Vel[0];
    ctx->calc_velocity_calc_velocity_prey = ctx->Vel[1];
    ctx->calc_velocity_calc_velocity_prez = ctx->Vel[2];

    ctx->GNSS_dir = direction * 180 / pi;

  }
}
