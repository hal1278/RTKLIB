/* Ported from rtkcore_df 3d5bae1daccf7416353b98a776ff7ed213c5f947: src/calc_satpos_next.cpp.
 * Equations and branch order retained; state is owned by core_context. */
#include "core_internal.h"
double core_newton(core_context *ctx, double, double, int);

static const double cs = 299792458.0;
static const double myu = 3.986004418e+14;
static const double omegae = 7.2921151467e-5;
static const double pi = 3.1415926535898;
static const double f = -4.442807633e-10;

#define J2_GLO 1.0826257E-3
#define OMGE_GLO 7.292115E-5
#define omg2 5.317494117322500E-009
#define MU_GLO 3.9860044E+14
#define RE_GLO 6378136.0

static double core_calc_glosvpos(core_context *ctx, double y0[], double t1, double* yout);
static double core_RK4(core_context *ctx, double y0[], double t1, double* yout);
static double core_satfunc(core_context *ctx, double y0[], double t1, double k[], double kout[]);

void core_calc_satpos_next(core_context *ctx, int rcvn) {
  if (rcvn < 0 || rcvn >= RCVN) { ctx->failed = 1; return; }
  int i, j;
  int prn;
  double range[PRN];
  double tt[PRN], tk[PRN], t_toc, a[PRN], n[PRN];
  double n0[PRN], mk[PRN], e[PRN], ek[PRN], sinvk[PRN], cosvk[PRN];
  double vk[PRN], dtr[PRN] = {0}, dk[PRN], duk[PRN], uk[PRN], drk[PRN], rk[PRN];
  double dik[PRN], ik[PRN], omegak[PRN], ypos2[PRN], xpos2[PRN], zpos2[PRN];
  double xpos[PRN], ypos[PRN], zpos[PRN], xposold[PRN] = {0},
                                          yposold[PRN] = {0};
  double xposold1[PRN], yposold1[PRN];
  double system_offset = 0, xxx[9] = {0};

  j = 0;
  for (i = 1; i <= PRN - 1; i++) ctx->SVpos_flag[rcvn][i] = 0;

  for (i = 0; i < ctx->SATn[rcvn]; i++) {
    prn = ctx->SVn[rcvn][i];

    if (prn == 0) continue;
    if (prn <= PRN_MAX_GJ) {
      const double receive_time = (rcvn == 1 ? ctx->GPSTIME : ctx->DGPSTIME) + ctx->Interval;
      GpsQzssSatState result;
      if (!core_calc_gps_qzss_satpos(ctx, prn, receive_time, ctx->Pr1[rcvn][prn], &(result))) {
        ctx->SVpos_flag[rcvn][prn] = 0;
        continue;
      }

      ctx->SVx_next[rcvn][prn] = result.x_m;
      ctx->SVy_next[rcvn][prn] = result.y_m;
      ctx->SVz_next[rcvn][prn] = result.z_m;
      ctx->SVpos_flag[rcvn][prn] = 1;
      continue;
    }

    if (prn <= PRN_MAX_C) {
      if (prn >= PRN_MIN_C)
        system_offset = -14.0;
      else if (prn >= PRN_MIN_E && prn <= PRN_MAX_E)
        system_offset = 0.0000000;
      else
        system_offset = 0;

      if (rcvn == 1)
        t_toc = ctx->GPSTIME + ctx->Interval + system_offset - ctx->Ephe.toe[prn];
      else if (rcvn == 0)
        t_toc = ctx->DGPSTIME + ctx->Interval + system_offset - ctx->Ephe.toe[prn];

      if (t_toc > 302400) t_toc = t_toc - 604800;
      if (t_toc < -302400) t_toc = t_toc + 604800;

      range[prn] =
          ctx->Pr1[rcvn][prn] + cs * (ctx->Ephe.af0[prn] + ctx->Ephe.af1[prn] * t_toc +
                                 ctx->Ephe.af2[prn] * t_toc * t_toc);

      range[prn] = range[prn] - cs * ctx->Ephe.tgd[prn];

      if (rcvn == 1)
        tt[prn] = ctx->GPSTIME + ctx->Interval + system_offset - range[prn] / cs;
      else if (rcvn == 0)
        tt[prn] = ctx->DGPSTIME + ctx->Interval + system_offset - range[prn] / cs;

      tk[prn] = tt[prn] - ctx->Ephe.toe[prn];

      if (tk[prn] > 302400) tk[prn] = tk[prn] - 604800;
      if (tk[prn] < -302400) tk[prn] = tk[prn] + 604800;

      a[prn] = ctx->Ephe.roota[prn] * ctx->Ephe.roota[prn];
      n0[prn] = sqrt(myu / (a[prn] * a[prn] * a[prn]));
      n[prn] = n0[prn] + ctx->Ephe.dn[prn];
      mk[prn] = ctx->Ephe.m0[prn] + n[prn] * tk[prn];
      e[prn] = ctx->Ephe.e[prn];

      ctx->Ephe.health[34] = 0;
      ctx->Ephe.health[35] = 0;
      ctx->Ephe.health[36] = 0;
      ctx->Ephe.health[39] = 0;

      if (ctx->Ephe.roota[prn] <= 0.1 && ctx->Ephe.roota[prn] >= -0.1 ||
          ctx->Ephe.health[prn] > 0.1) {

        j = 0;
      } else
        ctx->SVpos_flag[rcvn][prn] = 1;

      ek[prn] = core_newton(ctx, mk[prn], e[prn], prn);

      sinvk[prn] = sqrt(1.0 - e[prn] * e[prn]) * sin(ek[prn]) /
                   (1.0 - e[prn] * cos(ek[prn]));
      cosvk[prn] = (cos(ek[prn]) - e[prn]) / (1.0 - e[prn] * cos(ek[prn]));
      if (cosvk[prn] == 0 || e[prn] >= 1.0) {
        ((void)0);
        ((void)0);
        ctx->failed = 1; return;
      }
      vk[prn] = atan2(sinvk[prn], cosvk[prn]);

      if (ek[prn] >= 0)
        ek[prn] = acos((e[prn] + cos(vk[prn])) / (1.0 + e[prn] * cos(vk[prn])));
      else
        ek[prn] =
            -acos((e[prn] + cos(vk[prn])) / (1.0 + e[prn] * cos(vk[prn])));

      dtr[prn] = f * e[prn] * ctx->Ephe.roota[prn] * sin(ek[prn]);

      range[prn] = range[prn] + cs * dtr[prn];

      dk[prn] = vk[prn] + ctx->Ephe.omega[prn];
      duk[prn] =
          ctx->Ephe.cus[prn] * sin(2 * dk[prn]) + ctx->Ephe.cuc[prn] * cos(2 * dk[prn]);
      uk[prn] = dk[prn] + duk[prn];
      drk[prn] =
          ctx->Ephe.crc[prn] * cos(2 * dk[prn]) + ctx->Ephe.crs[prn] * sin(2 * dk[prn]);
      rk[prn] = a[prn] * (1.0 - e[prn] * cos(ek[prn])) + drk[prn];
      dik[prn] =
          ctx->Ephe.cic[prn] * cos(2 * dk[prn]) + ctx->Ephe.cis[prn] * sin(2 * dk[prn]);
      ik[prn] = ctx->Ephe.i0[prn] + dik[prn] + ctx->Ephe.di0[prn] * tk[prn];
      omegak[prn] = ctx->Ephe.omega0[prn] + (ctx->Ephe.domega0[prn] - omegae) * tk[prn] -
                    omegae * ctx->Ephe.toe[prn];

      xpos2[prn] = rk[prn] * cos(uk[prn]);
      ypos2[prn] = rk[prn] * sin(uk[prn]);
      xpos[prn] = xpos2[prn] * cos(omegak[prn]) -
                  ypos2[prn] * cos(ik[prn]) * sin(omegak[prn]);
      ypos[prn] = xpos2[prn] * sin(omegak[prn]) +
                  ypos2[prn] * cos(ik[prn]) * cos(omegak[prn]);
      zpos[prn] = ypos2[prn] * sin(ik[prn]);
      xposold1[prn] = xpos[prn];
      yposold1[prn] = ypos[prn];

      for (j = 1; j <= 2; j++) {
        xposold[prn] = +omegae * ypos[prn] * range[prn] / cs;
        yposold[prn] = -omegae * xpos[prn] * range[prn] / cs;
        xpos[prn] = xposold1[prn] + xposold[prn];
        ypos[prn] = yposold1[prn] + yposold[prn];
      }

      if (prn >= PRN_MIN_C && prn <= PRN_MIN_C + 4) {
        xposold[prn] = 0;
        yposold[prn] = 0;

        omegak[prn] = ctx->Ephe.omega0[prn] + ctx->Ephe.domega0[prn] * (tk[prn]) -
                      omegae * ctx->Ephe.toe[prn];

        xpos[prn] = xpos2[prn] * cos(omegak[prn]) -
                    ypos2[prn] * cos(ik[prn]) * sin(omegak[prn]);
        ypos[prn] = xpos2[prn] * sin(omegak[prn]) +
                    ypos2[prn] * cos(ik[prn]) * cos(omegak[prn]);
        zpos[prn] = ypos2[prn] * sin(ik[prn]);

        xpos2[prn] = xpos[prn];
        ypos2[prn] = ypos[prn] * cos(-5.0 * pi / 180.0) +
                     zpos[prn] * sin(-5.0 * pi / 180.0);
        zpos2[prn] = -1.0 * ypos[prn] * sin(-5.0 * pi / 180.0) +
                     zpos[prn] * cos(-5.0 * pi / 180.0);

        xpos[prn] = xpos2[prn] * cos(omegae * tk[prn]) +
                    ypos2[prn] * sin(omegae * tk[prn]);
        ypos[prn] = -1.0 * xpos2[prn] * sin(omegae * tk[prn]) +
                    ypos2[prn] * cos(omegae * tk[prn]);
        zpos[prn] = zpos2[prn];

        xposold1[prn] = xpos[prn];
        yposold1[prn] = ypos[prn];

        for (j = 1; j <= 2; j++) {
          xposold[prn] = +omegae * ypos[prn] * range[prn] / cs;
          yposold[prn] = -omegae * xpos[prn] * range[prn] / cs;
          xpos[prn] = xposold1[prn] + xposold[prn];
          ypos[prn] = yposold1[prn] + yposold[prn];
        }
      }

      ctx->SVx_next[rcvn][prn] = xpos[prn];
      ctx->SVy_next[rcvn][prn] = ypos[prn];
      ctx->SVz_next[rcvn][prn] = zpos[prn];

      ctx->SV_corrtime[rcvn][prn] = range[prn] - ctx->Pr1[rcvn][prn];

    }
    else {
      int TSTEP = 180;
      int i;
      int count = 0;
      double stock_toe[PRN] = {0};
      double G_dt[PRN] = {0.0};
      double G_tkmin[PRN] = {0.0};
      double y0[9] = {0.0};
      double tkmin, *yout = 0, yy0[9] = {0.0};
      yout = yy0;
      double xutc, temptime = 0.0, t1, leapsecond = ctx->LeapSecond;

      if (rcvn == 1)
        temptime = ctx->GPSTIME + ctx->Interval;
      else if (rcvn == 0)
        temptime = ctx->DGPSTIME + ctx->Interval;

      xutc = temptime - leapsecond;
      G_tkmin[prn] = xutc - ctx->Ephe.toc[prn];

      G_dt[prn] = ctx->Ephe.TauN[prn] + ctx->Ephe.GammaN[prn] * G_tkmin[prn];

      range[prn] = ctx->Pr1[rcvn][prn] + cs * G_dt[prn];

      G_tkmin[prn] = xutc - range[prn] / cs;

      G_tkmin[prn] = G_tkmin[prn] - ctx->Ephe.toc[prn];

      tkmin = G_tkmin[prn];

      if (!isfinite(tkmin) || fabs(tkmin) > 7200.0) {
        ctx->SVpos_flag[rcvn][prn] = 0;
        continue;
      }

      y0[0] = ctx->Ephe.Xp[prn];
      y0[1] = ctx->Ephe.Yp[prn];
      y0[2] = ctx->Ephe.Zp[prn];

      y0[3] = ctx->Ephe.Xv[prn];
      y0[4] = ctx->Ephe.Yv[prn];
      y0[5] = ctx->Ephe.Zv[prn];

      y0[6] = ctx->Ephe.Xa[prn];
      y0[7] = ctx->Ephe.Ya[prn];
      y0[8] = ctx->Ephe.Za[prn];

      if (ctx->Ephe.roota[prn] < 0.1)
        tkmin = 0;

      while ((fabs(tkmin)) >= TSTEP) {
        if (tkmin > 0) {
          t1 = TSTEP;
        } else {
          t1 = -TSTEP;
        }
        core_calc_glosvpos(ctx, y0, t1, yout);

        for (i = 0; i < 9; i++) y0[i] = yout[i];
        tkmin = tkmin - t1;
      }
      t1 = tkmin;
      core_calc_glosvpos(ctx, y0, t1, yout);

      for (i = 0; i < 9; i++) y0[i] = yout[i];

      ctx->SVx_next[rcvn][prn] = y0[0];
      ctx->SVy_next[rcvn][prn] = y0[1];
      ctx->SVz_next[rcvn][prn] = y0[2];

      omegak[prn] = omegae * range[prn] / cs;

      const double x = ctx->SVx_next[rcvn][prn];
      const double y = ctx->SVy_next[rcvn][prn];
      const double theta = omegak[prn];
      ctx->SVx_next[rcvn][prn] = x * cos(theta) + y * sin(theta);
      ctx->SVy_next[rcvn][prn] = -x * sin(theta) + y * cos(theta);

      ctx->SV_corrtime[rcvn][prn] = range[prn] - ctx->Pr1[rcvn][prn];

      if (G_tkmin[prn] > 7200 || ctx->SVx[rcvn][prn] > 10000000000000000 ||
          ctx->Ephe.health[prn] > 0.1 || ctx->Ephe.roota[prn] <= 0.1)
        ctx->SVpos_flag[rcvn][prn] = 0;
      else
        ctx->SVpos_flag[rcvn][prn] = 1;
    }

  }
}

double core_calc_glosvpos(core_context *ctx, double y0[], double t1, double* yout) {

  int i = 0;
  double b[9] = {0.0};
  for (i = 0; i < 9; i++)
    b[i] = y0
        [i];
  core_RK4(ctx, b, t1, yout);
  return 0;
}
double core_RK4(core_context *ctx, double b[], double t1, double* yout) {
  int i = 0;
  double dummy[9] = {0.0}, k1[9] = {0.0}, k2[9] = {0.0}, k3[9] = {0.0},
         k4[9] = {0.0}, kout[9] = {0.0};
  double y[9] = {0.0};
  core_satfunc(ctx, b, 1, dummy, kout);
  for (i = 0; i < 9; i++) k1[i] = kout[i];
  core_satfunc(ctx, b, t1 / 2, k1, kout);
  for (i = 0; i < 9; i++) k2[i] = kout[i];
  core_satfunc(ctx, b, t1 / 2, k2, kout);
  for (i = 0; i < 9; i++) k3[i] = kout[i];
  core_satfunc(ctx, b, t1, k3, kout);
  for (i = 0; i < 9; i++) k4[i] = kout[i];

  for (i = 0; i < 9; i++)
    y[i] = b[i] + t1 / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
  for (i = 0; i < 9; i++) yout[i] = y[i];
  return 0;
}
double core_satfunc(core_context *ctx, double b[], double t1, double k[], double* kout) {

  int i = 0;
  double r2 = 0.0, r3 = 0.0, a = 0.0, bb = 0.0, acc[3] = {0.0}, ydot[9] = {0.0};
  double yy0[9] = {0.0};
  for (i = 0; i < 9; i++) yy0[i] = b[i];

  for (i = 0; i < 9; i++) {
    yy0[i] = yy0[i] + t1 * k[i];
  }
  for (i = 0; i < 3; i++) r2 = r2 + yy0[i] * yy0[i];
  r3 = r2 * sqrt(r2);
  a = 1.5 * J2_GLO * MU_GLO * RE_GLO * RE_GLO / r2 / r3;
  bb = 5.0 * yy0[2] * yy0[2] / r2;

  for (i = 0; i < 3; i++) acc[i] = yy0[i + 6];
  for (i = 0; i < 3; i++) ydot[i] = yy0[i + 3];

  ydot[3] = -MU_GLO * yy0[0] / r3 - a * yy0[0] * (1.0 - bb) + omg2 * yy0[0] +
            2.0 * OMGE_GLO * yy0[4] + acc[0];
  ydot[4] = -MU_GLO * yy0[1] / r3 - a * yy0[1] * (1.0 - bb) + omg2 * yy0[1] -
            2.0 * OMGE_GLO * yy0[3] + acc[1];
  ydot[5] = -MU_GLO * yy0[2] / r3 - a * yy0[2] * (3.0 - bb) + acc[2];

  for (i = 0; i < 9; i++) kout[i] = ydot[i];
  return 0;
}
