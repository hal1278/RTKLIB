/* Ported from rtkcore_df 3d5bae1daccf7416353b98a776ff7ed213c5f947: src/calc_rtk_GQEBR_F9P.cpp.
 * Equations and branch order retained; state is owned by core_context. */
#include "core_internal.h"
static const double cs = 299792458.0;
static const double F1 = 1575420000.0;
static const double F2 = 1227600000.0;
static const double myu = 3.986005e+14;
static const double omegae = 7.2921151467e-5;
static const double pi = 3.1415926535898;
static const double f = -4.442807633e-10;

static const double B1 = 1561098000.0;

static const double B2 = 1268520000.0;
static const double E1 = 1575420000.0;
static const double E5B = 1207140000.0;

int core_seisu(core_context *ctx, double input);
void core_bias(core_context *ctx, double, double, double);
double core_calc_dop(core_context *ctx, int, int, int[]);
void core_select_sat(core_context *ctx, int[], int);
void core_w_inverse_float2(core_context *ctx, double[], int, int, int, int, int, int);
int core_minv(core_context *ctx, double[], double, int);
double core_calc_dop2(core_context *ctx, int, int[], int);
int lambda(int, int, const double*, const double*, double*, double*);

RtkSolution core_calc_rtk_GQEBR_F9P(core_context *ctx, int rcvn) {
  RtkSolution result = {0};
  int i, j, k, ndim;
  int prn;
  int max_prn_gps, max_prn_bei, max_prn_c, max_prn_glo, max_prn = 1;
  int kaisu = 0;
  int novalid = 0, miss = 0;
  int l = 0;
  int flag = 2, gpsnum = 0, glonum = 0, beinum = 0, galnum = 0, svn[PRN];

  double n_init[PRN * 2] = {0};
  double lrl[PRN], lrln[PRN];
  double lrlb[PRN], lrlnb[PRN];
  double lrlc[PRN], lrlnc[PRN], lrlr[PRN], lrlnr[PRN];
  double dx, dy, dz;
  double y[PRN] = {0};
  double eps;

  double ref_diff[PRN] = {0}, rov_diff[PRN] = {0}, ref_diff2[PRN] = {0},
         rov_diff2[PRN] = {0};

  double max_ele = 0;
  double dd_code[PRN], dd_carrier[PRN];
  double dd_code_l2[PRN], dd_carrier_l2[PRN];
  double n1[PRN] = {0}, n2[PRN] = {0};
  double n[PRN] = {0};
  double dx_float, dy_float, dz_float;
  double omomi[PRN] = {0}, distance;


  double threshold_ratio = ctx->Ratio_limit;
  int No_dp_flag = 1;

  int nsv = ctx->SATndual[rcvn] - 1 - 1 - 1 - 1;
  int nsvg;
  int nsvb;
  int nsvc;
  int nsvr;

  dx = 0;
  dy = 0;
  dz = 0;

  for (i = 0; i < PRN; i++) {
    lrl[i] = 0, lrln[i] = 0, lrlb[i] = 0, lrlnb[i] = 0, lrlc[i] = 0,
    lrlnc[i] = 0, lrlr[i] = 0, lrlnr[i] = 0;
    for (j = 0; j < PRN; j++) {
      ctx->work.lrk[i][j] = 0, ctx->work.lrkn[i][j] = 0;
    }
  }

  max_ele = 0;
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn <= PRN_MAX_GJ) gpsnum++;
    if (max_ele < ctx->Elevation[rcvn][prn] && prn <= PRN_MAX_GJ) {
      max_ele = ctx->Elevation[rcvn][prn];
      max_prn_gps = prn;
    }
  }
  max_ele = 0;
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn <= PRN_MAX_E && prn >= PRN_MIN_E) galnum++;
    if (max_ele < ctx->Elevation[rcvn][prn] && prn >= PRN_MIN_E &&
        prn <= PRN_MAX_E) {
      max_ele = ctx->Elevation[rcvn][prn];
      max_prn_bei = prn;
    }
  }
  max_ele = 0;
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn <= PRN_MAX_C && prn >= PRN_MIN_C) beinum++;
    if (max_ele < ctx->Elevation[rcvn][prn] && prn >= PRN_MIN_C &&
        prn <= PRN_MAX_C) {
      max_ele = ctx->Elevation[rcvn][prn];
      max_prn_c = prn;
    }
  }
  max_ele = 0;
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn <= PRN_MAX_R && prn >= PRN_MIN_R) glonum++;
    if (max_ele < ctx->Elevation[rcvn][prn] && prn >= PRN_MIN_R &&
        prn <= PRN_MAX_R) {
      max_ele = ctx->Elevation[rcvn][prn];
      max_prn_glo = prn;
    }
  }

  nsvg = gpsnum - 1;
  nsvc = beinum - 1;
  nsvb = galnum - 1;
  nsvr = glonum - 1;

  for (i = 0; i < PRN * PRN; i++) ctx->work.w[i] = 0;

  j = 0;

  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_bei && prn >= PRN_MIN_E && prn <= PRN_MAX_E) {
      dd_carrier[prn] = ((ctx->Cp1[0][prn] - ctx->Cp1[1][prn]) -
                         (ctx->Cp1[0][max_prn_bei] - ctx->Cp1[1][max_prn_bei]));
      dd_carrier_l2[prn] = ((ctx->Cp2[0][prn] - ctx->Cp2[1][prn]) -
                            (ctx->Cp2[0][max_prn_bei] - ctx->Cp2[1][max_prn_bei]));

      dd_code[prn] = (E1 / cs) * (ctx->Pr1[0][prn] - ctx->Pr1[1][prn]) -
                     (E1 / cs) * (ctx->Pr1[0][max_prn_bei] - ctx->Pr1[1][max_prn_bei]);
      dd_code_l2[prn] =
          (E5B / cs) * (ctx->Pr2[0][prn] - ctx->Pr2[1][prn]) -
          (E5B / cs) * (ctx->Pr2[0][max_prn_bei] - ctx->Pr2[1][max_prn_bei]);

      ctx->OmomiPR[j] =
          ctx->Code_noise + 1 * ctx->Code_noise / sin(ctx->Elevation[rcvn][prn] * pi / 180.0);
      ctx->OmomiCR[j] = ctx->Carrier_noise +
                   1 * ctx->Carrier_noise / sin(ctx->Elevation[rcvn][prn] * pi / 180.0);

      ctx->OmomiPR[j] = ctx->OmomiPR[j] * ctx->OmomiPR[j];
      ctx->OmomiCR[j] = ctx->OmomiCR[j] * ctx->OmomiCR[j];
      j++;

    }
  }

  j = 0;

  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_c && prn >= PRN_MIN_C && prn <= PRN_MAX_C) {
      dd_carrier[prn] = ((ctx->Cp1[0][prn] - ctx->Cp1[1][prn]) -
                         (ctx->Cp1[0][max_prn_c] - ctx->Cp1[1][max_prn_c]));
      dd_carrier_l2[prn] = ((ctx->Cp2[0][prn] - ctx->Cp2[1][prn]) -
                            (ctx->Cp2[0][max_prn_c] - ctx->Cp2[1][max_prn_c]));

      dd_code[prn] = (B1 / cs) * ((ctx->Pr1[0][prn] - ctx->Pr1[1][prn]) -
                                  (ctx->Pr1[0][max_prn_c] - ctx->Pr1[1][max_prn_c]));
      dd_code_l2[prn] = (B2 / cs) * ((ctx->Pr2[0][prn] - ctx->Pr2[1][prn]) -
                                     (ctx->Pr2[0][max_prn_c] - ctx->Pr2[1][max_prn_c]));

      ctx->OmomiPB[j] =
          ctx->Code_noise + 1 * ctx->Code_noise / sin(ctx->Elevation[rcvn][prn] * pi / 180.0);
      ctx->OmomiCB[j] = ctx->Carrier_noise +
                   1 * ctx->Carrier_noise / sin(ctx->Elevation[rcvn][prn] * pi / 180.0);

      ctx->OmomiPB[j] = ctx->OmomiPB[j] * ctx->OmomiPB[j];
      ctx->OmomiCB[j] = ctx->OmomiCB[j] * ctx->OmomiCB[j];
      j++;

    }
  }

  j = 0;

  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_gps && prn <= PRN_MAX_GJ) {

      dd_carrier[prn] = ((ctx->Cp1[0][prn] - ctx->Cp1[1][prn]) -
                         (ctx->Cp1[0][max_prn_gps] - ctx->Cp1[1][max_prn_gps]));
      dd_carrier_l2[prn] = ((ctx->Cp2[0][prn] - ctx->Cp2[1][prn]) -
                            (ctx->Cp2[0][max_prn_gps] - ctx->Cp2[1][max_prn_gps]));

      dd_code[prn] = F1 / cs *
                     ((ctx->Pr1[0][prn] - ctx->Pr1[1][prn]) -
                      (ctx->Pr1[0][max_prn_gps] - ctx->Pr1[1][max_prn_gps]));
      dd_code_l2[prn] = F2 / cs *
                        ((ctx->Pr2[0][prn] - ctx->Pr2[1][prn]) -
                         (ctx->Pr2[0][max_prn_gps] - ctx->Pr2[1][max_prn_gps]));

      ctx->OmomiP[j] =
          ctx->Code_noise + 1 * ctx->Code_noise / sin(ctx->Elevation[rcvn][prn] * pi / 180.0);
      ctx->OmomiC[j] = ctx->Carrier_noise +
                  1 * ctx->Carrier_noise / sin(ctx->Elevation[rcvn][prn] * pi / 180.0);

      ctx->OmomiP[j] = ctx->OmomiP[j] * ctx->OmomiP[j];
      ctx->OmomiC[j] = ctx->OmomiC[j] * ctx->OmomiC[j];
      j++;

    }
  }

  j = 0;

  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_glo && prn >= PRN_MIN_R && prn <= PRN_MAX_R) {

      dd_carrier[prn] = ((ctx->Cp1[0][prn] - ctx->Cp1[1][prn]) -
                         (ctx->Cp1[0][max_prn_glo] - ctx->Cp1[1][max_prn_glo]));
      dd_carrier_l2[prn] = ((ctx->Cp2[0][prn] - ctx->Cp2[1][prn]) -
                            (ctx->Cp2[0][max_prn_glo] - ctx->Cp2[1][max_prn_glo]));

      dd_code[prn] =
          (ctx->GF1[prn] / cs) * (ctx->Pr1[0][prn] - ctx->Pr1[1][prn]) -
          (ctx->GF1[max_prn_glo] / cs) * (ctx->Pr1[0][max_prn_glo] - ctx->Pr1[1][max_prn_glo]);
      dd_code_l2[prn] =
          (ctx->GF2[prn] / cs) * (ctx->Pr2[0][prn] - ctx->Pr2[1][prn]) -
          (ctx->GF2[max_prn_glo] / cs) * (ctx->Pr2[0][max_prn_glo] - ctx->Pr2[1][max_prn_glo]);

      ctx->OmomiPRR[j] =
          ctx->Code_noise + 1 * ctx->Code_noise / sin(ctx->Elevation[rcvn][prn] * pi / 180.0);
      ctx->OmomiCRR[j] = ctx->Carrier_noise +
                    1 * ctx->Carrier_noise / sin(ctx->Elevation[rcvn][prn] * pi / 180.0);

      ctx->OmomiPRR[j] = ctx->OmomiPRR[j] * ctx->OmomiPRR[j];
      ctx->OmomiCRR[j] = ctx->OmomiCRR[j] * ctx->OmomiCRR[j];
      j++;

    }
  }

  flag = 33;
  core_w_inverse_float2(ctx, ctx->work.w, ctx->SATndual[rcvn] - 4, flag, nsvg, nsvb, nsvc, nsvr);
  if (ctx->failed) { return result; }

  j = 0;

  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_gps && prn <= PRN_MAX_GJ) {
      svn[j] = prn;
      y[j++] = dd_carrier[prn];
    }
  }
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_c && prn <= PRN_MAX_C && prn >= PRN_MIN_C) {
      svn[j] = prn;
      y[j++] = dd_carrier[prn];
    }
  }
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_bei && prn <= PRN_MAX_E && prn >= PRN_MIN_E) {
      svn[j] = prn;
      y[j++] = dd_carrier[prn];
    }
  }
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_glo && prn <= PRN_MAX_R && prn >= PRN_MIN_R) {
      svn[j] = prn;
      y[j++] = dd_carrier[prn];
    }
  }

  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_gps && prn <= PRN_MAX_GJ) y[j++] = dd_carrier_l2[prn];
  }
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_c && prn <= PRN_MAX_C && prn >= PRN_MIN_C)
      y[j++] = dd_carrier_l2[prn];
  }
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_bei && prn <= PRN_MAX_E && prn >= PRN_MIN_E)
      y[j++] = dd_carrier_l2[prn];
  }
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_glo && prn <= PRN_MAX_R && prn >= PRN_MIN_R)
      y[j++] = dd_carrier_l2[prn];
  }

  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_gps && prn <= PRN_MAX_GJ) y[j++] = dd_code[prn];
  }
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_c && prn <= PRN_MAX_C && prn >= PRN_MIN_C)
      y[j++] = dd_code[prn];
  }
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_bei && prn <= PRN_MAX_E && prn >= PRN_MIN_E)
      y[j++] = dd_code[prn];
  }
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_glo && prn <= PRN_MAX_R && prn >= PRN_MIN_R)
      y[j++] = dd_code[prn];
  }

  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_gps && prn <= PRN_MAX_GJ) y[j++] = dd_code_l2[prn];
  }
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_c && prn <= PRN_MAX_C && prn >= PRN_MIN_C)
      y[j++] = dd_code_l2[prn];
  }
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_bei && prn <= PRN_MAX_E && prn >= PRN_MIN_E)
      y[j++] = dd_code_l2[prn];
  }
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_glo && prn <= PRN_MAX_R && prn >= PRN_MIN_R)
      y[j++] = dd_code_l2[prn];
  }
  distance = 0;

  lrl[0] = ctx->SVx[0][max_prn_gps] - ctx->Ref_pos[0][1];
  lrl[1] = ctx->SVy[0][max_prn_gps] - ctx->Ref_pos[1][1];
  lrl[2] = ctx->SVz[0][max_prn_gps] - ctx->Ref_pos[2][1];
  lrln[0] = lrl[0] / sqrt(lrl[0] * lrl[0] + lrl[1] * lrl[1] + lrl[2] * lrl[2]);
  lrln[1] = lrl[1] / sqrt(lrl[0] * lrl[0] + lrl[1] * lrl[1] + lrl[2] * lrl[2]);
  lrln[2] = lrl[2] / sqrt(lrl[0] * lrl[0] + lrl[1] * lrl[1] + lrl[2] * lrl[2]);
  j = 0;
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_gps && prn <= PRN_MAX_GJ) {
      ctx->work.lrk[0][j] = ctx->SVx[0][prn] - ctx->Ref_pos[0][1];
      ctx->work.lrk[1][j] = ctx->SVy[0][prn] - ctx->Ref_pos[1][1];
      ctx->work.lrk[2][j] = ctx->SVz[0][prn] - ctx->Ref_pos[2][1];
      ctx->work.lrkn[0][j] =
          ctx->work.lrk[0][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      ctx->work.lrkn[1][j] =
          ctx->work.lrk[1][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      ctx->work.lrkn[2][j] =
          ctx->work.lrk[2][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      j++;
    }
  }

  lrlc[0] = ctx->SVx[0][max_prn_c] - ctx->Ref_pos[0][1];
  lrlc[1] = ctx->SVy[0][max_prn_c] - ctx->Ref_pos[1][1];
  lrlc[2] = ctx->SVz[0][max_prn_c] - ctx->Ref_pos[2][1];
  lrlnc[0] =
      lrlc[0] / sqrt(lrlc[0] * lrlc[0] + lrlc[1] * lrlc[1] + lrlc[2] * lrlc[2]);
  lrlnc[1] =
      lrlc[1] / sqrt(lrlc[0] * lrlc[0] + lrlc[1] * lrlc[1] + lrlc[2] * lrlc[2]);
  lrlnc[2] =
      lrlc[2] / sqrt(lrlc[0] * lrlc[0] + lrlc[1] * lrlc[1] + lrlc[2] * lrlc[2]);
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_c && prn <= PRN_MAX_C && prn >= PRN_MIN_C) {
      ctx->work.lrk[0][j] = ctx->SVx[0][prn] - ctx->Ref_pos[0][1];
      ctx->work.lrk[1][j] = ctx->SVy[0][prn] - ctx->Ref_pos[1][1];
      ctx->work.lrk[2][j] = ctx->SVz[0][prn] - ctx->Ref_pos[2][1];
      ctx->work.lrkn[0][j] =
          ctx->work.lrk[0][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      ctx->work.lrkn[1][j] =
          ctx->work.lrk[1][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      ctx->work.lrkn[2][j] =
          ctx->work.lrk[2][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      j++;
    }
  }

  lrlb[0] = ctx->SVx[0][max_prn_bei] - ctx->Ref_pos[0][1];
  lrlb[1] = ctx->SVy[0][max_prn_bei] - ctx->Ref_pos[1][1];
  lrlb[2] = ctx->SVz[0][max_prn_bei] - ctx->Ref_pos[2][1];
  lrlnb[0] =
      lrlb[0] / sqrt(lrlb[0] * lrlb[0] + lrlb[1] * lrlb[1] + lrlb[2] * lrlb[2]);
  lrlnb[1] =
      lrlb[1] / sqrt(lrlb[0] * lrlb[0] + lrlb[1] * lrlb[1] + lrlb[2] * lrlb[2]);
  lrlnb[2] =
      lrlb[2] / sqrt(lrlb[0] * lrlb[0] + lrlb[1] * lrlb[1] + lrlb[2] * lrlb[2]);
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_bei && prn <= PRN_MAX_E && prn >= PRN_MIN_E) {
      ctx->work.lrk[0][j] = ctx->SVx[0][prn] - ctx->Ref_pos[0][1];
      ctx->work.lrk[1][j] = ctx->SVy[0][prn] - ctx->Ref_pos[1][1];
      ctx->work.lrk[2][j] = ctx->SVz[0][prn] - ctx->Ref_pos[2][1];
      ctx->work.lrkn[0][j] =
          ctx->work.lrk[0][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      ctx->work.lrkn[1][j] =
          ctx->work.lrk[1][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      ctx->work.lrkn[2][j] =
          ctx->work.lrk[2][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      j++;
    }
  }

  lrlr[0] = ctx->SVx[0][max_prn_glo] - ctx->Ref_pos[0][1];
  lrlr[1] = ctx->SVy[0][max_prn_glo] - ctx->Ref_pos[1][1];
  lrlr[2] = ctx->SVz[0][max_prn_glo] - ctx->Ref_pos[2][1];
  lrlnr[0] =
      lrlr[0] / sqrt(lrlr[0] * lrlr[0] + lrlr[1] * lrlr[1] + lrlr[2] * lrlr[2]);
  lrlnr[1] =
      lrlr[1] / sqrt(lrlr[0] * lrlr[0] + lrlr[1] * lrlr[1] + lrlr[2] * lrlr[2]);
  lrlnr[2] =
      lrlr[2] / sqrt(lrlr[0] * lrlr[0] + lrlr[1] * lrlr[1] + lrlr[2] * lrlr[2]);
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_glo && prn <= PRN_MAX_R && prn >= PRN_MIN_R) {
      ctx->work.lrk[0][j] = ctx->SVx[0][prn] - ctx->Ref_pos[0][1];
      ctx->work.lrk[1][j] = ctx->SVy[0][prn] - ctx->Ref_pos[1][1];
      ctx->work.lrk[2][j] = ctx->SVz[0][prn] - ctx->Ref_pos[2][1];
      ctx->work.lrkn[0][j] =
          ctx->work.lrk[0][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      ctx->work.lrkn[1][j] =
          ctx->work.lrk[1][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      ctx->work.lrkn[2][j] =
          ctx->work.lrk[2][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      j++;
    }
  }

  int iter;
  for (iter = 1; iter <= 4; iter++) {

    for (i = 0; i < nsv * 2 + 3; i++) {
      for (j = 0; j < nsv * 4; j++) {
        if (j < nsvg)
          ctx->work.g[i + j * (nsv * 2 + 3)] =
              -1.0 * (ctx->work.lrkn[i][j % nsv] - lrln[i]) * F1 / cs;
        else if (j >= nsvg && j < nsvg + nsvc)
          ctx->work.g[i + j * (nsv * 2 + 3)] =
              -1.0 * (ctx->work.lrkn[i][j % nsv] * B1 / cs - lrlnc[i] * B1 / cs);
        else if (j >= nsvg + nsvc && j < nsvg + nsvc + nsvb)
          ctx->work.g[i + j * (nsv * 2 + 3)] =
              -1.0 * (ctx->work.lrkn[i][j % nsv] * E1 / cs - lrlnb[i] * E1 / cs);
        else if (j >= nsvg + nsvc + nsvb && j < nsvg + nsvc + nsvb + nsvr)
          ctx->work.g[i + j * (nsv * 2 + 3)] =
              -1.0 * (ctx->work.lrkn[i][j % nsv] * ctx->GF1[svn[j % nsv]] / cs -
                      lrlnr[i] * ctx->GF1[max_prn_glo] / cs);

        else if (j >= nsvg + nsvc + nsvb + nsvr &&
                 j < 2 * nsvg + nsvc + nsvb + nsvr)
          ctx->work.g[i + j * (nsv * 2 + 3)] =
              -1.0 * (ctx->work.lrkn[i][j % nsv] - lrln[i]) * F2 / cs;
        else if (j >= 2 * nsvg + nsvc + nsvb + nsvr &&
                 j < 2 * nsvg + 2 * nsvc + nsvb + nsvr)
          ctx->work.g[i + j * (nsv * 2 + 3)] =
              -1.0 * (ctx->work.lrkn[i][j % nsv] * B2 / cs - lrlnc[i] * B2 / cs);
        else if (j >= 2 * nsvg + 2 * nsvc + nsvb + nsvr &&
                 j < 2 * nsvg + 2 * nsvc + 2 * nsvb + nsvr)
          ctx->work.g[i + j * (nsv * 2 + 3)] =
              -1.0 * (ctx->work.lrkn[i][j % nsv] * E5B / cs - lrlnb[i] * E5B / cs);
        else if (j >= 2 * nsvg + 2 * nsvc + 2 * nsvb + nsvr &&
                 j < 2 * nsvg + 2 * nsvc + 2 * nsvb + 2 * nsvr)
          ctx->work.g[i + j * (nsv * 2 + 3)] =
              -1.0 * (ctx->work.lrkn[i][j % nsv] * ctx->GF2[svn[j % nsv]] / cs -
                      lrlnr[i] * ctx->GF2[max_prn_glo] / cs);

        else if (j >= 2 * nsvg + 2 * nsvc + 2 * nsvb + 2 * nsvr &&
                 j < 3 * nsvg + 2 * nsvc + 2 * nsvb + 2 * nsvr)
          ctx->work.g[i + j * (nsv * 2 + 3)] =
              -1.0 * (ctx->work.lrkn[i][j % nsv] - lrln[i]) * F1 / cs;
        else if (j >= 3 * nsvg + 2 * nsvc + 2 * nsvb + 2 * nsvr &&
                 j < 3 * nsvg + 3 * nsvc + 2 * nsvb + 2 * nsvr)
          ctx->work.g[i + j * (nsv * 2 + 3)] =
              -1.0 * (ctx->work.lrkn[i][j % nsv] * B1 / cs - lrlnc[i] * B1 / cs);
        else if (j >= 3 * nsvg + 3 * nsvc + 2 * nsvb + 2 * nsvr &&
                 j < 3 * nsvg + 3 * nsvc + 3 * nsvb + 2 * nsvr)
          ctx->work.g[i + j * (nsv * 2 + 3)] =
              -1.0 * (ctx->work.lrkn[i][j % nsv] * E1 / cs - lrlnb[i] * E1 / cs);
        else if (j >= 3 * nsvg + 3 * nsvc + 3 * nsvb + 2 * nsvr &&
                 j < 3 * nsvg + 3 * nsvc + 3 * nsvb + 3 * nsvr)
          ctx->work.g[i + j * (nsv * 2 + 3)] =
              -1.0 * (ctx->work.lrkn[i][j % nsv] * ctx->GF1[svn[j % nsv]] / cs -
                      lrlnr[i] * ctx->GF1[max_prn_glo] / cs);

        else if (j >= 3 * nsvg + 3 * nsvc + 3 * nsvb + 3 * nsvr &&
                 j < 4 * nsvg + 3 * nsvc + 3 * nsvb + 3 * nsvr)
          ctx->work.g[i + j * (nsv * 2 + 3)] =
              -1.0 * (ctx->work.lrkn[i][j % nsv] - lrln[i]) * F2 / cs;
        else if (j >= 4 * nsvg + 3 * nsvc + 3 * nsvb + 3 * nsvr &&
                 j < 4 * nsvg + 4 * nsvc + 3 * nsvb + 3 * nsvr)
          ctx->work.g[i + j * (nsv * 2 + 3)] =
              -1.0 * (ctx->work.lrkn[i][j % nsv] * B2 / cs - lrlnc[i] * B2 / cs);
        else if (j >= 4 * nsvg + 4 * nsvc + 3 * nsvb + 3 * nsvr &&
                 j < 4 * nsvg + 4 * nsvc + 4 * nsvb + 3 * nsvr)
          ctx->work.g[i + j * (nsv * 2 + 3)] =
              -1.0 * (ctx->work.lrkn[i][j % nsv] * E5B / cs - lrlnb[i] * E5B / cs);
        else if (j >= 4 * nsvg + 4 * nsvc + 4 * nsvb + 3 * nsvr &&
                 j < 4 * nsvg + 4 * nsvc + 4 * nsvb + 4 * nsvr)
          ctx->work.g[i + j * (nsv * 2 + 3)] =
              -1.0 * (ctx->work.lrkn[i][j % nsv] * ctx->GF2[svn[j % nsv]] / cs -
                      lrlnr[i] * ctx->GF2[max_prn_glo] / cs);
      }
    }
    for (i = 0; i < (nsv * 2 + 3) * nsv; i++) {
      if ((i - 3) % (nsv * 2 + 3 + 1) == 0 && i < (3 + nsv * 2) * (gpsnum - 1))
        ctx->work.g[i] = 1.0;
      if ((i - 3) % (nsv * 2 + 3 + 1) == 0 && i > (3 + nsv * 2) * (gpsnum - 1))
        ctx->work.g[i] = 1.0;
    }
    for (i = (nsv * 2 + 3) * nsv; i < (nsv * 2 + 3) * nsv * 2; i++) {
      if ((i - 3) % (nsv * 2 + 3 + 1) == 0 &&
          i < (nsv * 2 + 3) * nsv + (3 + nsv * 2) * (gpsnum - 1))
        ctx->work.g[i] = 1.0;
      if ((i - 3) % (nsv * 2 + 3 + 1) == 0 &&
          i > (nsv * 2 + 3) * nsv + (3 + nsv * 2) * (gpsnum - 1))
        ctx->work.g[i] = 1.0;
    }

    for (i = 0; i < nsv * 4; i++) {
      for (j = 0; j < nsv * 2 + 3; j++) {
        ctx->work.gt[i + j * nsv * 4] = ctx->work.g[i * (nsv * 2 + 3) + j];
      }
    }

    for (i = 0; i < PRN * PRN; i++) {
      ctx->work.gtw[i] = 0;
      ctx->work.gtwg[i] = 0;
      ctx->work.gtwg_gtw[i] = 0;
    }

    for (i = 0; i < nsv * 2 + 3; i++) {
      for (j = 0; j < nsv * 4; j++) {
        for (k = 0; k < nsv * 4; k++) {
          ctx->work.gtw[i * nsv * 4 + j] =
              ctx->work.gtw[i * nsv * 4 + j] + ctx->work.gt[k + i * nsv * 4] * ctx->work.w[k * nsv * 4 + j];
        }
      }
    }

    for (i = 0; i < nsv * 2 + 3; i++) {
      for (j = 0; j < nsv * 2 + 3; j++) {
        for (k = 0; k < nsv * 4; k++) {
          ctx->work.gtwg[i * (nsv * 2 + 3) + j] =
              ctx->work.gtwg[i * (nsv * 2 + 3) + j] +
              ctx->work.gtw[k + i * nsv * 4] * ctx->work.g[k * (nsv * 2 + 3) + j];
        }
      }
    }

    eps = 1.0e-25;
    if (core_minv(ctx, ctx->work.gtwg, eps, nsv * 2 + 3)) { return result; }

    for (i = 0; i < nsv * 2 + 3; i++) {
      for (j = 0; j < nsv * 4; j++) {
        for (k = 0; k <= nsv * 2 + 3; k++) {
          ctx->work.gtwg_gtw[i * nsv * 4 + j] =
              ctx->work.gtwg_gtw[i * nsv * 4 + j] +
              ctx->work.gtwg[k + i * (nsv * 2 + 3)] * ctx->work.gtw[k * nsv * 4 + j];
        }
      }
    }

    if (iter == 1) {
      j = 0;
      for (i = 0; i < ctx->SATndual[rcvn]; i++) {
        prn = ctx->SVndual[rcvn][i];
        if (prn != max_prn_gps && prn <= PRN_MAX_GJ) {
          ref_diff[j] = sqrt((ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) *
                                 (ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) +
                             (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) *
                                 (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) +
                             (ctx->SVz[1][prn] - ctx->Ref_pos[2][1]) *
                                 (ctx->SVz[1][prn] - ctx->Ref_pos[2][1])) *
                            F1 / cs -
                        sqrt((ctx->SVx[1][max_prn_gps] - ctx->Ref_pos[0][1]) *
                                 (ctx->SVx[1][max_prn_gps] - ctx->Ref_pos[0][1]) +
                             (ctx->SVy[1][max_prn_gps] - ctx->Ref_pos[1][1]) *
                                 (ctx->SVy[1][max_prn_gps] - ctx->Ref_pos[1][1]) +
                             (ctx->SVz[1][max_prn_gps] - ctx->Ref_pos[2][1]) *
                                 (ctx->SVz[1][max_prn_gps] - ctx->Ref_pos[2][1])) *
                            F1 / cs;
          ref_diff2[j] = sqrt((ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) *
                                  (ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) +
                              (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) *
                                  (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) +
                              (ctx->SVz[1][prn] - ctx->Ref_pos[2][1]) *
                                  (ctx->SVz[1][prn] - ctx->Ref_pos[2][1])) *
                             F2 / cs -
                         sqrt((ctx->SVx[1][max_prn_gps] - ctx->Ref_pos[0][1]) *
                                  (ctx->SVx[1][max_prn_gps] - ctx->Ref_pos[0][1]) +
                              (ctx->SVy[1][max_prn_gps] - ctx->Ref_pos[1][1]) *
                                  (ctx->SVy[1][max_prn_gps] - ctx->Ref_pos[1][1]) +
                              (ctx->SVz[1][max_prn_gps] - ctx->Ref_pos[2][1]) *
                                  (ctx->SVz[1][max_prn_gps] - ctx->Ref_pos[2][1])) *
                             F2 / cs;
          j++;
        }
      }
      for (i = 0; i < ctx->SATndual[rcvn]; i++) {
        prn = ctx->SVndual[rcvn][i];
        if (prn != max_prn_c && prn <= PRN_MAX_C && prn >= PRN_MIN_C) {
          ref_diff[j] = sqrt((ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) *
                                 (ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) +
                             (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) *
                                 (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) +
                             (ctx->SVz[1][prn] - ctx->Ref_pos[2][1]) *
                                 (ctx->SVz[1][prn] - ctx->Ref_pos[2][1])) *
                            B1 / cs -
                        sqrt((ctx->SVx[1][max_prn_c] - ctx->Ref_pos[0][1]) *
                                 (ctx->SVx[1][max_prn_c] - ctx->Ref_pos[0][1]) +
                             (ctx->SVy[1][max_prn_c] - ctx->Ref_pos[1][1]) *
                                 (ctx->SVy[1][max_prn_c] - ctx->Ref_pos[1][1]) +
                             (ctx->SVz[1][max_prn_c] - ctx->Ref_pos[2][1]) *
                                 (ctx->SVz[1][max_prn_c] - ctx->Ref_pos[2][1])) *
                            B1 / cs;
          ref_diff2[j] = sqrt((ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) *
                                  (ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) +
                              (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) *
                                  (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) +
                              (ctx->SVz[1][prn] - ctx->Ref_pos[2][1]) *
                                  (ctx->SVz[1][prn] - ctx->Ref_pos[2][1])) *
                             B2 / cs -
                         sqrt((ctx->SVx[1][max_prn_c] - ctx->Ref_pos[0][1]) *
                                  (ctx->SVx[1][max_prn_c] - ctx->Ref_pos[0][1]) +
                              (ctx->SVy[1][max_prn_c] - ctx->Ref_pos[1][1]) *
                                  (ctx->SVy[1][max_prn_c] - ctx->Ref_pos[1][1]) +
                              (ctx->SVz[1][max_prn_c] - ctx->Ref_pos[2][1]) *
                                  (ctx->SVz[1][max_prn_c] - ctx->Ref_pos[2][1])) *
                             B2 / cs;
          j++;
        }
      }
      for (i = 0; i < ctx->SATndual[rcvn]; i++) {
        prn = ctx->SVndual[rcvn][i];
        if (prn != max_prn_bei && prn <= PRN_MAX_E && prn >= PRN_MIN_E) {
          ref_diff[j] = sqrt((ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) *
                                 (ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) +
                             (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) *
                                 (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) +
                             (ctx->SVz[1][prn] - ctx->Ref_pos[2][1]) *
                                 (ctx->SVz[1][prn] - ctx->Ref_pos[2][1])) *
                            E1 / cs -
                        sqrt((ctx->SVx[1][max_prn_bei] - ctx->Ref_pos[0][1]) *
                                 (ctx->SVx[1][max_prn_bei] - ctx->Ref_pos[0][1]) +
                             (ctx->SVy[1][max_prn_bei] - ctx->Ref_pos[1][1]) *
                                 (ctx->SVy[1][max_prn_bei] - ctx->Ref_pos[1][1]) +
                             (ctx->SVz[1][max_prn_bei] - ctx->Ref_pos[2][1]) *
                                 (ctx->SVz[1][max_prn_bei] - ctx->Ref_pos[2][1])) *
                            E1 / cs;
          ref_diff2[j] = sqrt((ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) *
                                  (ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) +
                              (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) *
                                  (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) +
                              (ctx->SVz[1][prn] - ctx->Ref_pos[2][1]) *
                                  (ctx->SVz[1][prn] - ctx->Ref_pos[2][1])) *
                             E5B / cs -
                         sqrt((ctx->SVx[1][max_prn_bei] - ctx->Ref_pos[0][1]) *
                                  (ctx->SVx[1][max_prn_bei] - ctx->Ref_pos[0][1]) +
                              (ctx->SVy[1][max_prn_bei] - ctx->Ref_pos[1][1]) *
                                  (ctx->SVy[1][max_prn_bei] - ctx->Ref_pos[1][1]) +
                              (ctx->SVz[1][max_prn_bei] - ctx->Ref_pos[2][1]) *
                                  (ctx->SVz[1][max_prn_bei] - ctx->Ref_pos[2][1])) *
                             E5B / cs;
          j++;
        }
      }
      for (i = 0; i < ctx->SATndual[rcvn]; i++) {
        prn = ctx->SVndual[rcvn][i];
        if (prn != max_prn_glo && prn <= PRN_MAX_R && prn >= PRN_MIN_R) {
          ref_diff[j] = sqrt((ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) *
                                 (ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) +
                             (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) *
                                 (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) +
                             (ctx->SVz[1][prn] - ctx->Ref_pos[2][1]) *
                                 (ctx->SVz[1][prn] - ctx->Ref_pos[2][1])) *
                            ctx->GF1[prn] / cs -
                        sqrt((ctx->SVx[1][max_prn_glo] - ctx->Ref_pos[0][1]) *
                                 (ctx->SVx[1][max_prn_glo] - ctx->Ref_pos[0][1]) +
                             (ctx->SVy[1][max_prn_glo] - ctx->Ref_pos[1][1]) *
                                 (ctx->SVy[1][max_prn_glo] - ctx->Ref_pos[1][1]) +
                             (ctx->SVz[1][max_prn_glo] - ctx->Ref_pos[2][1]) *
                                 (ctx->SVz[1][max_prn_glo] - ctx->Ref_pos[2][1])) *
                            ctx->GF1[max_prn_glo] / cs;
          ref_diff2[j] = sqrt((ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) *
                                  (ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) +
                              (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) *
                                  (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) +
                              (ctx->SVz[1][prn] - ctx->Ref_pos[2][1]) *
                                  (ctx->SVz[1][prn] - ctx->Ref_pos[2][1])) *
                             ctx->GF2[prn] / cs -
                         sqrt((ctx->SVx[1][max_prn_glo] - ctx->Ref_pos[0][1]) *
                                  (ctx->SVx[1][max_prn_glo] - ctx->Ref_pos[0][1]) +
                              (ctx->SVy[1][max_prn_glo] - ctx->Ref_pos[1][1]) *
                                  (ctx->SVy[1][max_prn_glo] - ctx->Ref_pos[1][1]) +
                              (ctx->SVz[1][max_prn_glo] - ctx->Ref_pos[2][1]) *
                                  (ctx->SVz[1][max_prn_glo] - ctx->Ref_pos[2][1])) *
                             ctx->GF2[max_prn_glo] / cs;
          j++;
        }
      }
      for (i = 0; i < j; i++) ref_diff[i] = ref_diff[i];
      for (i = j; i < j * 2; i++) ref_diff[i] = ref_diff2[i - j];
      for (i = j * 2; i < j * 3; i++) ref_diff[i] = ref_diff[i - j * 2];
      for (i = j * 3; i < j * 4; i++) ref_diff[i] = ref_diff2[i - j * 3];
    }

    j = 0;
    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (prn != max_prn_gps && prn <= PRN_MAX_GJ) {
        rov_diff[j] =
            sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                 ctx->work.lrk[2][j] * ctx->work.lrk[2][j]) *
                F1 / cs -
            sqrt(lrl[0] * lrl[0] + lrl[1] * lrl[1] + lrl[2] * lrl[2]) * F1 / cs;
        rov_diff2[j] =
            sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                 ctx->work.lrk[2][j] * ctx->work.lrk[2][j]) *
                F2 / cs -
            sqrt(lrl[0] * lrl[0] + lrl[1] * lrl[1] + lrl[2] * lrl[2]) * F2 / cs;
        j++;
      }
    }
    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (prn != max_prn_c && prn <= PRN_MAX_C && prn >= PRN_MIN_C) {
        rov_diff[j] =
            sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                 ctx->work.lrk[2][j] * ctx->work.lrk[2][j]) *
                B1 / cs -
            sqrt(lrlc[0] * lrlc[0] + lrlc[1] * lrlc[1] + lrlc[2] * lrlc[2]) *
                B1 / cs;
        rov_diff2[j] =
            sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                 ctx->work.lrk[2][j] * ctx->work.lrk[2][j]) *
                B2 / cs -
            sqrt(lrlc[0] * lrlc[0] + lrlc[1] * lrlc[1] + lrlc[2] * lrlc[2]) *
                B2 / cs;
        j++;
      }
    }
    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (prn != max_prn_bei && prn <= PRN_MAX_E && prn >= PRN_MIN_E) {
        rov_diff[j] =
            sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                 ctx->work.lrk[2][j] * ctx->work.lrk[2][j]) *
                E1 / cs -
            sqrt(lrlb[0] * lrlb[0] + lrlb[1] * lrlb[1] + lrlb[2] * lrlb[2]) *
                E1 / cs;
        rov_diff2[j] =
            sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                 ctx->work.lrk[2][j] * ctx->work.lrk[2][j]) *
                E5B / cs -
            sqrt(lrlb[0] * lrlb[0] + lrlb[1] * lrlb[1] + lrlb[2] * lrlb[2]) *
                E5B / cs;
        j++;
      }
    }
    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (prn != max_prn_glo && prn <= PRN_MAX_R && prn >= PRN_MIN_R) {
        rov_diff[j] =
            sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                 ctx->work.lrk[2][j] * ctx->work.lrk[2][j]) *
                ctx->GF1[prn] / cs -
            sqrt(lrlr[0] * lrlr[0] + lrlr[1] * lrlr[1] + lrlr[2] * lrlr[2]) *
                ctx->GF1[max_prn_glo] / cs;
        rov_diff2[j] =
            sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                 ctx->work.lrk[2][j] * ctx->work.lrk[2][j]) *
                ctx->GF2[prn] / cs -
            sqrt(lrlr[0] * lrlr[0] + lrlr[1] * lrlr[1] + lrlr[2] * lrlr[2]) *
                ctx->GF2[max_prn_glo] / cs;
        j++;
      }
    }

    for (i = 0; i < j; i++) rov_diff[i] = rov_diff[i];
    for (i = j; i < j * 2; i++) rov_diff[i] = rov_diff2[i - j];
    for (i = j * 2; i < j * 3; i++) rov_diff[i] = rov_diff[i - j * 2];
    for (i = j * 3; i < j * 4; i++) rov_diff[i] = rov_diff2[i - j * 3];

    if (ctx->Doppler == 1 && No_dp_flag == 0) {
      for (i = 0; i < nsv * 4; i++) {
        dx = dx;
        dy = dy;
        dz = dz;
        if (iter == 4) {
          for (j = 3; j < nsv * 2 + 3; j++) n[j - 3] = n_init[j - 3];
        }
      }
    } else {
      for (i = 0; i < nsv * 4; i++) {
        dx = dx + ctx->work.gtwg_gtw[i] * (y[i] + ref_diff[i] - rov_diff[i]);
        dy = dy + ctx->work.gtwg_gtw[i + nsv * 4] * (y[i] + ref_diff[i] - rov_diff[i]);
        dz =
            dz + ctx->work.gtwg_gtw[i + nsv * 4 * 2] * (y[i] + ref_diff[i] - rov_diff[i]);

        if (iter == 4) {
          for (j = 3; j < nsv * 2 + 3; j++)
            n[j - 3] = n[j - 3] + ctx->work.gtwg_gtw[i + nsv * 4 * j] *
                                      (y[i] + ref_diff[i] - rov_diff[i]);
        }
      }
    }

    lrl[0] = ctx->SVx[0][max_prn_gps] - (ctx->Ref_pos[0][1] + dx);
    lrl[1] = ctx->SVy[0][max_prn_gps] - (ctx->Ref_pos[1][1] + dy);
    lrl[2] = ctx->SVz[0][max_prn_gps] - (ctx->Ref_pos[2][1] + dz);
    lrln[0] =
        lrl[0] / sqrt(lrl[0] * lrl[0] + lrl[1] * lrl[1] + lrl[2] * lrl[2]);
    lrln[1] =
        lrl[1] / sqrt(lrl[0] * lrl[0] + lrl[1] * lrl[1] + lrl[2] * lrl[2]);
    lrln[2] =
        lrl[2] / sqrt(lrl[0] * lrl[0] + lrl[1] * lrl[1] + lrl[2] * lrl[2]);
    j = 0;
    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (prn != max_prn_gps && prn <= PRN_MAX_GJ) {
        ctx->work.lrk[0][j] = ctx->SVx[0][prn] - (ctx->Ref_pos[0][1] + dx);
        ctx->work.lrk[1][j] = ctx->SVy[0][prn] - (ctx->Ref_pos[1][1] + dy);
        ctx->work.lrk[2][j] = ctx->SVz[0][prn] - (ctx->Ref_pos[2][1] + dz);
        ctx->work.lrkn[0][j] =
            ctx->work.lrk[0][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        ctx->work.lrkn[1][j] =
            ctx->work.lrk[1][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        ctx->work.lrkn[2][j] =
            ctx->work.lrk[2][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        j++;
      }
    }

    lrlc[0] = ctx->SVx[0][max_prn_c] - (ctx->Ref_pos[0][1] + dx);
    lrlc[1] = ctx->SVy[0][max_prn_c] - (ctx->Ref_pos[1][1] + dy);
    lrlc[2] = ctx->SVz[0][max_prn_c] - (ctx->Ref_pos[2][1] + dz);
    lrlnc[0] = lrlc[0] /
               sqrt(lrlc[0] * lrlc[0] + lrlc[1] * lrlc[1] + lrlc[2] * lrlc[2]);
    lrlnc[1] = lrlc[1] /
               sqrt(lrlc[0] * lrlc[0] + lrlc[1] * lrlc[1] + lrlc[2] * lrlc[2]);
    lrlnc[2] = lrlc[2] /
               sqrt(lrlc[0] * lrlc[0] + lrlc[1] * lrlc[1] + lrlc[2] * lrlc[2]);
    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (prn != max_prn_c && prn <= PRN_MAX_C && prn >= PRN_MIN_C) {
        ctx->work.lrk[0][j] = ctx->SVx[0][prn] - (ctx->Ref_pos[0][1] + dx);
        ctx->work.lrk[1][j] = ctx->SVy[0][prn] - (ctx->Ref_pos[1][1] + dy);
        ctx->work.lrk[2][j] = ctx->SVz[0][prn] - (ctx->Ref_pos[2][1] + dz);
        ctx->work.lrkn[0][j] =
            ctx->work.lrk[0][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        ctx->work.lrkn[1][j] =
            ctx->work.lrk[1][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        ctx->work.lrkn[2][j] =
            ctx->work.lrk[2][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        j++;
      }
    }

    lrlb[0] = ctx->SVx[0][max_prn_bei] - (ctx->Ref_pos[0][1] + dx);
    lrlb[1] = ctx->SVy[0][max_prn_bei] - (ctx->Ref_pos[1][1] + dy);
    lrlb[2] = ctx->SVz[0][max_prn_bei] - (ctx->Ref_pos[2][1] + dz);
    lrlnb[0] = lrlb[0] /
               sqrt(lrlb[0] * lrlb[0] + lrlb[1] * lrlb[1] + lrlb[2] * lrlb[2]);
    lrlnb[1] = lrlb[1] /
               sqrt(lrlb[0] * lrlb[0] + lrlb[1] * lrlb[1] + lrlb[2] * lrlb[2]);
    lrlnb[2] = lrlb[2] /
               sqrt(lrlb[0] * lrlb[0] + lrlb[1] * lrlb[1] + lrlb[2] * lrlb[2]);

    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (prn != max_prn_bei && prn <= PRN_MAX_E && prn >= PRN_MIN_E) {
        ctx->work.lrk[0][j] = ctx->SVx[0][prn] - (ctx->Ref_pos[0][1] + dx);
        ctx->work.lrk[1][j] = ctx->SVy[0][prn] - (ctx->Ref_pos[1][1] + dy);
        ctx->work.lrk[2][j] = ctx->SVz[0][prn] - (ctx->Ref_pos[2][1] + dz);
        ctx->work.lrkn[0][j] =
            ctx->work.lrk[0][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        ctx->work.lrkn[1][j] =
            ctx->work.lrk[1][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        ctx->work.lrkn[2][j] =
            ctx->work.lrk[2][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        j++;
      }
    }

    lrlr[0] = ctx->SVx[0][max_prn_glo] - (ctx->Ref_pos[0][1] + dx);
    lrlr[1] = ctx->SVy[0][max_prn_glo] - (ctx->Ref_pos[1][1] + dy);
    lrlr[2] = ctx->SVz[0][max_prn_glo] - (ctx->Ref_pos[2][1] + dz);
    lrlnr[0] = lrlr[0] /
               sqrt(lrlr[0] * lrlr[0] + lrlr[1] * lrlr[1] + lrlr[2] * lrlr[2]);
    lrlnr[1] = lrlr[1] /
               sqrt(lrlr[0] * lrlr[0] + lrlr[1] * lrlr[1] + lrlr[2] * lrlr[2]);
    lrlnr[2] = lrlr[2] /
               sqrt(lrlr[0] * lrlr[0] + lrlr[1] * lrlr[1] + lrlr[2] * lrlr[2]);

    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (prn != max_prn_glo && prn <= PRN_MAX_R && prn >= PRN_MIN_R) {
        ctx->work.lrk[0][j] = ctx->SVx[0][prn] - (ctx->Ref_pos[0][1] + dx);
        ctx->work.lrk[1][j] = ctx->SVy[0][prn] - (ctx->Ref_pos[1][1] + dy);
        ctx->work.lrk[2][j] = ctx->SVz[0][prn] - (ctx->Ref_pos[2][1] + dz);
        ctx->work.lrkn[0][j] =
            ctx->work.lrk[0][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        ctx->work.lrkn[1][j] =
            ctx->work.lrk[1][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        ctx->work.lrkn[2][j] =
            ctx->work.lrk[2][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        j++;
      }
    }

  }

  dx_float = dx;
  dy_float = dy;
  dz_float = dz;
  if (isfinite(dx_float) && isfinite(dy_float) && isfinite(dz_float)) {
    result.quality = CORE_FLOAT;
    result.ecef_m[0] = dx_float + ctx->Ref_pos[0][1];
    result.ecef_m[1] = dy_float + ctx->Ref_pos[1][1];
    result.ecef_m[2] = dz_float + ctx->Ref_pos[2][1];
    result.satellite_count = ctx->SATn[rcvn];
  }

  double F[PRN] = {0}, s[PRN] = {0};

  j = 0;
  for (i = 0; i <= (nsv * 2 + 3) * (nsv * 2 + 3); i++) {
    if (i >= (nsv * 2 + 3) * 3) {
      ctx->work.q[j] = ctx->work.gtwg[i];
      j++;
      if (i % (nsv * 2 + 3) == 0) j--;
      if ((i - 1) % (nsv * 2 + 3) == 0) j--;
      if ((i - 2) % (nsv * 2 + 3) == 0) j--;
    }
  }

  k = 0;
  ndim = nsv * 2;
  double det = 1.0, buf;
  for (i = 0; i < ndim; i++) {
    for (j = 0; j < nsv * 2; j++) {
      ctx->work.aa[i][j] = ctx->work.q[k++];
    }
  }

  for (i = 0; i < ndim; i++) {
    for (j = 0; j < ndim; j++) {
      if (i < j) {
        buf = ctx->work.aa[j][i] / ctx->work.aa[i][i];
        for (k = 0; k < ndim; k++) {
          ctx->work.aa[j][k] -= ctx->work.aa[i][k] * buf;
        }
      }
    }
  }

  for (i = 0; i < ndim; i++) {
    det *= ctx->work.aa[i][i];
  }
  det = pow(det, 1.0 / (nsv * 2 * 2));

  if (!ctx->ar_enabled) return result;
  if (lambda(nsv * 2, 2, n, ctx->work.q, F, s) != 0) {
    ctx->Ratio = 0.0;
    return result;
  }

  j = 0;
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_gps && prn <= PRN_MAX_GJ)
      omomi[j++] = ctx->Elevation[rcvn][prn] / 90.0;
  }
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_c && prn >= PRN_MIN_C && prn <= PRN_MAX_C)
      omomi[j++] = ctx->Elevation[rcvn][prn] / 90.0;
  }
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_bei && prn <= PRN_MAX_E && prn >= PRN_MIN_E)
      omomi[j++] = ctx->Elevation[rcvn][prn] / 90.0;
  }
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_glo && prn <= PRN_MAX_R && prn >= PRN_MIN_R)
      omomi[j++] = ctx->Elevation[rcvn][prn] / 90.0;
  }

  dx = 0;
  dy = 0;
  dz = 0;

  for (i = nsv * 2; i < nsv * 4;
       i++)
    F[i] = 0;

  lrl[0] = ctx->SVx[0][max_prn_gps] - (ctx->Ref_pos[0][1] + dx);
  lrl[1] = ctx->SVy[0][max_prn_gps] - (ctx->Ref_pos[1][1] + dy);
  lrl[2] = ctx->SVz[0][max_prn_gps] - (ctx->Ref_pos[2][1] + dz);
  lrln[0] = lrl[0] / sqrt(lrl[0] * lrl[0] + lrl[1] * lrl[1] + lrl[2] * lrl[2]);
  lrln[1] = lrl[1] / sqrt(lrl[0] * lrl[0] + lrl[1] * lrl[1] + lrl[2] * lrl[2]);
  lrln[2] = lrl[2] / sqrt(lrl[0] * lrl[0] + lrl[1] * lrl[1] + lrl[2] * lrl[2]);
  j = 0;
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_gps && prn <= PRN_MAX_GJ) {
      ctx->work.lrk[0][j] = ctx->SVx[0][prn] - (ctx->Ref_pos[0][1] + dx);
      ctx->work.lrk[1][j] = ctx->SVy[0][prn] - (ctx->Ref_pos[1][1] + dy);
      ctx->work.lrk[2][j] = ctx->SVz[0][prn] - (ctx->Ref_pos[2][1] + dz);
      ctx->work.lrkn[0][j] =
          ctx->work.lrk[0][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      ctx->work.lrkn[1][j] =
          ctx->work.lrk[1][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      ctx->work.lrkn[2][j] =
          ctx->work.lrk[2][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      j++;
    }
  }

  lrlc[0] = ctx->SVx[0][max_prn_c] - (ctx->Ref_pos[0][1] + dx);
  lrlc[1] = ctx->SVy[0][max_prn_c] - (ctx->Ref_pos[1][1] + dy);
  lrlc[2] = ctx->SVz[0][max_prn_c] - (ctx->Ref_pos[2][1] + dz);
  lrlnc[0] =
      lrlc[0] / sqrt(lrlc[0] * lrlc[0] + lrlc[1] * lrlc[1] + lrlc[2] * lrlc[2]);
  lrlnc[1] =
      lrlc[1] / sqrt(lrlc[0] * lrlc[0] + lrlc[1] * lrlc[1] + lrlc[2] * lrlc[2]);
  lrlnc[2] =
      lrlc[2] / sqrt(lrlc[0] * lrlc[0] + lrlc[1] * lrlc[1] + lrlc[2] * lrlc[2]);
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_c && prn <= PRN_MAX_C && prn >= PRN_MIN_C) {
      ctx->work.lrk[0][j] = ctx->SVx[0][prn] - (ctx->Ref_pos[0][1] + dx);
      ctx->work.lrk[1][j] = ctx->SVy[0][prn] - (ctx->Ref_pos[1][1] + dy);
      ctx->work.lrk[2][j] = ctx->SVz[0][prn] - (ctx->Ref_pos[2][1] + dz);
      ctx->work.lrkn[0][j] =
          ctx->work.lrk[0][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      ctx->work.lrkn[1][j] =
          ctx->work.lrk[1][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      ctx->work.lrkn[2][j] =
          ctx->work.lrk[2][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      j++;
    }
  }

  lrlb[0] = ctx->SVx[0][max_prn_bei] - (ctx->Ref_pos[0][1] + dx);
  lrlb[1] = ctx->SVy[0][max_prn_bei] - (ctx->Ref_pos[1][1] + dy);
  lrlb[2] = ctx->SVz[0][max_prn_bei] - (ctx->Ref_pos[2][1] + dz);
  lrlnb[0] =
      lrlb[0] / sqrt(lrlb[0] * lrlb[0] + lrlb[1] * lrlb[1] + lrlb[2] * lrlb[2]);
  lrlnb[1] =
      lrlb[1] / sqrt(lrlb[0] * lrlb[0] + lrlb[1] * lrlb[1] + lrlb[2] * lrlb[2]);
  lrlnb[2] =
      lrlb[2] / sqrt(lrlb[0] * lrlb[0] + lrlb[1] * lrlb[1] + lrlb[2] * lrlb[2]);
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_bei && prn <= PRN_MAX_E && prn >= PRN_MIN_E) {
      ctx->work.lrk[0][j] = ctx->SVx[0][prn] - (ctx->Ref_pos[0][1] + dx);
      ctx->work.lrk[1][j] = ctx->SVy[0][prn] - (ctx->Ref_pos[1][1] + dy);
      ctx->work.lrk[2][j] = ctx->SVz[0][prn] - (ctx->Ref_pos[2][1] + dz);
      ctx->work.lrkn[0][j] =
          ctx->work.lrk[0][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      ctx->work.lrkn[1][j] =
          ctx->work.lrk[1][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      ctx->work.lrkn[2][j] =
          ctx->work.lrk[2][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      j++;
    }
  }

  lrlr[0] = ctx->SVx[0][max_prn_glo] - (ctx->Ref_pos[0][1] + dx);
  lrlr[1] = ctx->SVy[0][max_prn_glo] - (ctx->Ref_pos[1][1] + dy);
  lrlr[2] = ctx->SVz[0][max_prn_glo] - (ctx->Ref_pos[2][1] + dz);
  lrlnr[0] =
      lrlr[0] / sqrt(lrlr[0] * lrlr[0] + lrlr[1] * lrlr[1] + lrlr[2] * lrlr[2]);
  lrlnr[1] =
      lrlr[1] / sqrt(lrlr[0] * lrlr[0] + lrlr[1] * lrlr[1] + lrlr[2] * lrlr[2]);
  lrlnr[2] =
      lrlr[2] / sqrt(lrlr[0] * lrlr[0] + lrlr[1] * lrlr[1] + lrlr[2] * lrlr[2]);
  for (i = 0; i < ctx->SATndual[rcvn]; i++) {
    prn = ctx->SVndual[rcvn][i];
    if (prn != max_prn_glo && prn <= PRN_MAX_R && prn >= PRN_MIN_R) {
      ctx->work.lrk[0][j] = ctx->SVx[0][prn] - (ctx->Ref_pos[0][1] + dx);
      ctx->work.lrk[1][j] = ctx->SVy[0][prn] - (ctx->Ref_pos[1][1] + dy);
      ctx->work.lrk[2][j] = ctx->SVz[0][prn] - (ctx->Ref_pos[2][1] + dz);
      ctx->work.lrkn[0][j] =
          ctx->work.lrk[0][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      ctx->work.lrkn[1][j] =
          ctx->work.lrk[1][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      ctx->work.lrkn[2][j] =
          ctx->work.lrk[2][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
      j++;
    }
  }

  for (iter = 1; iter <= 7; iter++) {
    if (iter == 1) {
      for (i = 0; i < nsvg + nsvc + nsvb + nsvr; i++) {
        y[i] = y[i];
      }

    }

    for (i = 0; i <= 2; i++) {
      for (j = 0; j < nsvg; j++) {
        ctx->work.g[i + j * 3] = -1.0 * (ctx->work.lrkn[i][j] - lrln[i]) * F1 / cs;
      }
      for (j = nsvg; j < nsvg + nsvc; j++) {
        ctx->work.g[i + j * 3] = -1.0 * (ctx->work.lrkn[i][j] * B1 / cs - lrlnc[i] * B1 / cs);
      }
      for (j = nsvg + nsvc; j < nsvg + nsvc + nsvb; j++) {
        ctx->work.g[i + j * 3] = -1.0 * (ctx->work.lrkn[i][j] * E1 / cs - lrlnb[i] * E1 / cs);
      }
      for (j = nsvg + nsvc + nsvb; j < nsvg + nsvc + nsvb + nsvr; j++) {
        ctx->work.g[i + j * 3] = -1.0 * (ctx->work.lrkn[i][j] * ctx->GF1[svn[j]] / cs -
                               lrlnr[i] * ctx->GF1[max_prn_glo] / cs);
      }
    }

    for (i = 0; i < nsv; i++) {
      for (j = 0; j < 3; j++) {
        ctx->work.gt[i + j * nsv] = ctx->work.g[i * 3 + j];
      }
    }

    for (i = 0; i < nsv; i++) {
      for (j = 0; j < 3; j++) {
        ctx->work.gt[i + j * nsv] = ctx->work.gt[i + j * nsv] * omomi[i];
      }
    }

    for (i = 0; i <= 8; i++) ctx->work.g3[i] = 0;

    for (i = 0; i < nsv; i++) {
      ctx->work.g3[0] = ctx->work.g3[0] + ctx->work.gt[i] * ctx->work.g[i * 3];
      ctx->work.g3[1] = ctx->work.g3[1] + ctx->work.gt[i] * ctx->work.g[i * 3 + 1];
      ctx->work.g3[2] = ctx->work.g3[2] + ctx->work.gt[i] * ctx->work.g[i * 3 + 2];
      ctx->work.g3[3] = ctx->work.g3[3] + ctx->work.gt[i + nsv] * ctx->work.g[i * 3];
      ctx->work.g3[4] = ctx->work.g3[4] + ctx->work.gt[i + nsv] * ctx->work.g[i * 3 + 1];
      ctx->work.g3[5] = ctx->work.g3[5] + ctx->work.gt[i + nsv] * ctx->work.g[i * 3 + 2];
      ctx->work.g3[6] = ctx->work.g3[6] + ctx->work.gt[i + nsv * 2] * ctx->work.g[i * 3];
      ctx->work.g3[7] = ctx->work.g3[7] + ctx->work.gt[i + nsv * 2] * ctx->work.g[i * 3 + 1];
      ctx->work.g3[8] = ctx->work.g3[8] + ctx->work.gt[i + nsv * 2] * ctx->work.g[i * 3 + 2];
    }

    eps = 1.0e-25;
    if (core_minv(ctx, ctx->work.g3, eps, 3)) { return result; }

    for (i = 0; i < (nsv) * 3; i++) ctx->work.g2[i] = 0;

    for (i = 0; i < nsv; i++) {
      for (j = 0; j < 3; j++) {
        ctx->work.g2[i] = ctx->work.g2[i] + ctx->work.g3[j] * ctx->work.gt[i + nsv * j];
        ctx->work.g2[nsv + i] = ctx->work.g2[nsv + i] + ctx->work.g3[j + 3] * ctx->work.gt[i + nsv * j];
        ctx->work.g2[nsv * 2 + i] = ctx->work.g2[nsv * 2 + i] + ctx->work.g3[j + 6] * ctx->work.gt[i + nsv * j];
      }
    }

    if (iter == 1) {
      j = 0;
      for (i = 0; i < ctx->SATndual[rcvn]; i++) {
        prn = ctx->SVndual[rcvn][i];
        if (prn != max_prn_gps && prn <= PRN_MAX_GJ) {
          ref_diff[j] = sqrt((ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) *
                                 (ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) +
                             (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) *
                                 (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) +
                             (ctx->SVz[1][prn] - ctx->Ref_pos[2][1]) *
                                 (ctx->SVz[1][prn] - ctx->Ref_pos[2][1])) -
                        sqrt((ctx->SVx[1][max_prn_gps] - ctx->Ref_pos[0][1]) *
                                 (ctx->SVx[1][max_prn_gps] - ctx->Ref_pos[0][1]) +
                             (ctx->SVy[1][max_prn_gps] - ctx->Ref_pos[1][1]) *
                                 (ctx->SVy[1][max_prn_gps] - ctx->Ref_pos[1][1]) +
                             (ctx->SVz[1][max_prn_gps] - ctx->Ref_pos[2][1]) *
                                 (ctx->SVz[1][max_prn_gps] - ctx->Ref_pos[2][1]));
          ref_diff[j] = ref_diff[j] * F1 / cs;
          j++;
        }
      }

      for (i = 0; i < ctx->SATndual[rcvn]; i++) {
        prn = ctx->SVndual[rcvn][i];
        if (prn != max_prn_c && prn <= PRN_MAX_C && prn >= PRN_MIN_C) {
          ref_diff[j] = sqrt((ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) *
                                 (ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) +
                             (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) *
                                 (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) +
                             (ctx->SVz[1][prn] - ctx->Ref_pos[2][1]) *
                                 (ctx->SVz[1][prn] - ctx->Ref_pos[2][1])) *
                            B1 / cs -
                        sqrt((ctx->SVx[1][max_prn_c] - ctx->Ref_pos[0][1]) *
                                 (ctx->SVx[1][max_prn_c] - ctx->Ref_pos[0][1]) +
                             (ctx->SVy[1][max_prn_c] - ctx->Ref_pos[1][1]) *
                                 (ctx->SVy[1][max_prn_c] - ctx->Ref_pos[1][1]) +
                             (ctx->SVz[1][max_prn_c] - ctx->Ref_pos[2][1]) *
                                 (ctx->SVz[1][max_prn_c] - ctx->Ref_pos[2][1])) *
                            B1 / cs;
          j++;
        }
      }

      for (i = 0; i < ctx->SATndual[rcvn]; i++) {
        prn = ctx->SVndual[rcvn][i];
        if (prn != max_prn_bei && prn <= PRN_MAX_E && prn >= PRN_MIN_E) {
          ref_diff[j] = sqrt((ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) *
                                 (ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) +
                             (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) *
                                 (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) +
                             (ctx->SVz[1][prn] - ctx->Ref_pos[2][1]) *
                                 (ctx->SVz[1][prn] - ctx->Ref_pos[2][1])) *
                            E1 / cs -
                        sqrt((ctx->SVx[1][max_prn_bei] - ctx->Ref_pos[0][1]) *
                                 (ctx->SVx[1][max_prn_bei] - ctx->Ref_pos[0][1]) +
                             (ctx->SVy[1][max_prn_bei] - ctx->Ref_pos[1][1]) *
                                 (ctx->SVy[1][max_prn_bei] - ctx->Ref_pos[1][1]) +
                             (ctx->SVz[1][max_prn_bei] - ctx->Ref_pos[2][1]) *
                                 (ctx->SVz[1][max_prn_bei] - ctx->Ref_pos[2][1])) *
                            E1 / cs;
          j++;
        }
      }

      for (i = 0; i < ctx->SATndual[rcvn]; i++) {
        prn = ctx->SVndual[rcvn][i];
        if (prn != max_prn_glo && prn <= PRN_MAX_R && prn >= PRN_MIN_R) {
          ref_diff[j] = sqrt((ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) *
                                 (ctx->SVx[1][prn] - ctx->Ref_pos[0][1]) +
                             (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) *
                                 (ctx->SVy[1][prn] - ctx->Ref_pos[1][1]) +
                             (ctx->SVz[1][prn] - ctx->Ref_pos[2][1]) *
                                 (ctx->SVz[1][prn] - ctx->Ref_pos[2][1])) *
                            ctx->GF1[prn] / cs -
                        sqrt((ctx->SVx[1][max_prn_glo] - ctx->Ref_pos[0][1]) *
                                 (ctx->SVx[1][max_prn_glo] - ctx->Ref_pos[0][1]) +
                             (ctx->SVy[1][max_prn_glo] - ctx->Ref_pos[1][1]) *
                                 (ctx->SVy[1][max_prn_glo] - ctx->Ref_pos[1][1]) +
                             (ctx->SVz[1][max_prn_glo] - ctx->Ref_pos[2][1]) *
                                 (ctx->SVz[1][max_prn_glo] - ctx->Ref_pos[2][1])) *
                            ctx->GF1[max_prn_glo] / cs;
          j++;
        }
      }
    }

    j = 0;
    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (prn != max_prn_gps && prn <= PRN_MAX_GJ) {
        rov_diff[j] = sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                           ctx->work.lrk[2][j] * ctx->work.lrk[2][j]) -
                      sqrt(lrl[0] * lrl[0] + lrl[1] * lrl[1] + lrl[2] * lrl[2]);
        rov_diff[j] = rov_diff[j] * F1 / cs;
        j++;
      }
    }
    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (prn != max_prn_c && prn <= PRN_MAX_C && prn >= PRN_MIN_C) {
        rov_diff[j] =
            sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                 ctx->work.lrk[2][j] * ctx->work.lrk[2][j]) -
            sqrt(lrlc[0] * lrlc[0] + lrlc[1] * lrlc[1] + lrlc[2] * lrlc[2]);
        rov_diff[j] = rov_diff[j] * B1 / cs;
        j++;
      }
    }
    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (prn != max_prn_bei && prn <= PRN_MAX_E && prn >= PRN_MIN_E) {
        rov_diff[j] =
            sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                 ctx->work.lrk[2][j] * ctx->work.lrk[2][j]) *
                E1 / cs -
            sqrt(lrlb[0] * lrlb[0] + lrlb[1] * lrlb[1] + lrlb[2] * lrlb[2]) *
                E1 / cs;
        j++;
      }
    }
    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (prn != max_prn_glo && prn <= PRN_MAX_R && prn >= PRN_MIN_R) {
        rov_diff[j] =
            sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                 ctx->work.lrk[2][j] * ctx->work.lrk[2][j]) *
                ctx->GF1[prn] / cs -
            sqrt(lrlr[0] * lrlr[0] + lrlr[1] * lrlr[1] + lrlr[2] * lrlr[2]) *
                ctx->GF1[max_prn_glo] / cs;
        j++;
      }
    }

    for (i = 0; i < nsv; i++) {
      dx = dx + ctx->work.g2[i] * (y[i] + ref_diff[i] - rov_diff[i] - F[i]);
      dy = dy + ctx->work.g2[i + nsv] * (y[i] + ref_diff[i] - rov_diff[i] - F[i]);
      dz = dz + ctx->work.g2[i + nsv * 2] * (y[i] + ref_diff[i] - rov_diff[i] - F[i]);
    }

    lrl[0] = ctx->SVx[0][max_prn_gps] - (ctx->Ref_pos[0][1] + dx);
    lrl[1] = ctx->SVy[0][max_prn_gps] - (ctx->Ref_pos[1][1] + dy);
    lrl[2] = ctx->SVz[0][max_prn_gps] - (ctx->Ref_pos[2][1] + dz);
    lrln[0] =
        lrl[0] / sqrt(lrl[0] * lrl[0] + lrl[1] * lrl[1] + lrl[2] * lrl[2]);
    lrln[1] =
        lrl[1] / sqrt(lrl[0] * lrl[0] + lrl[1] * lrl[1] + lrl[2] * lrl[2]);
    lrln[2] =
        lrl[2] / sqrt(lrl[0] * lrl[0] + lrl[1] * lrl[1] + lrl[2] * lrl[2]);
    j = 0;
    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (prn != max_prn_gps && prn <= PRN_MAX_GJ) {
        ctx->work.lrk[0][j] = ctx->SVx[0][prn] - (ctx->Ref_pos[0][1] + dx);
        ctx->work.lrk[1][j] = ctx->SVy[0][prn] - (ctx->Ref_pos[1][1] + dy);
        ctx->work.lrk[2][j] = ctx->SVz[0][prn] - (ctx->Ref_pos[2][1] + dz);
        ctx->work.lrkn[0][j] =
            ctx->work.lrk[0][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        ctx->work.lrkn[1][j] =
            ctx->work.lrk[1][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        ctx->work.lrkn[2][j] =
            ctx->work.lrk[2][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        j++;
      }
    }

    lrlc[0] = ctx->SVx[0][max_prn_c] - (ctx->Ref_pos[0][1] + dx);
    lrlc[1] = ctx->SVy[0][max_prn_c] - (ctx->Ref_pos[1][1] + dy);
    lrlc[2] = ctx->SVz[0][max_prn_c] - (ctx->Ref_pos[2][1] + dz);
    lrlnc[0] = lrlc[0] /
               sqrt(lrlc[0] * lrlc[0] + lrlc[1] * lrlc[1] + lrlc[2] * lrlc[2]);
    lrlnc[1] = lrlc[1] /
               sqrt(lrlc[0] * lrlc[0] + lrlc[1] * lrlc[1] + lrlc[2] * lrlc[2]);
    lrlnc[2] = lrlc[2] /
               sqrt(lrlc[0] * lrlc[0] + lrlc[1] * lrlc[1] + lrlc[2] * lrlc[2]);
    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (prn != max_prn_c && prn <= PRN_MAX_C && prn >= PRN_MIN_C) {
        ctx->work.lrk[0][j] = ctx->SVx[0][prn] - (ctx->Ref_pos[0][1] + dx);
        ctx->work.lrk[1][j] = ctx->SVy[0][prn] - (ctx->Ref_pos[1][1] + dy);
        ctx->work.lrk[2][j] = ctx->SVz[0][prn] - (ctx->Ref_pos[2][1] + dz);
        ctx->work.lrkn[0][j] =
            ctx->work.lrk[0][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        ctx->work.lrkn[1][j] =
            ctx->work.lrk[1][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        ctx->work.lrkn[2][j] =
            ctx->work.lrk[2][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        j++;
      }
    }

    lrlb[0] = ctx->SVx[0][max_prn_bei] - (ctx->Ref_pos[0][1] + dx);
    lrlb[1] = ctx->SVy[0][max_prn_bei] - (ctx->Ref_pos[1][1] + dy);
    lrlb[2] = ctx->SVz[0][max_prn_bei] - (ctx->Ref_pos[2][1] + dz);
    lrlnb[0] = lrlb[0] /
               sqrt(lrlb[0] * lrlb[0] + lrlb[1] * lrlb[1] + lrlb[2] * lrlb[2]);
    lrlnb[1] = lrlb[1] /
               sqrt(lrlb[0] * lrlb[0] + lrlb[1] * lrlb[1] + lrlb[2] * lrlb[2]);
    lrlnb[2] = lrlb[2] /
               sqrt(lrlb[0] * lrlb[0] + lrlb[1] * lrlb[1] + lrlb[2] * lrlb[2]);
    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (prn != max_prn_bei && prn <= PRN_MAX_E && prn >= PRN_MIN_E) {
        ctx->work.lrk[0][j] = ctx->SVx[0][prn] - (ctx->Ref_pos[0][1] + dx);
        ctx->work.lrk[1][j] = ctx->SVy[0][prn] - (ctx->Ref_pos[1][1] + dy);
        ctx->work.lrk[2][j] = ctx->SVz[0][prn] - (ctx->Ref_pos[2][1] + dz);
        ctx->work.lrkn[0][j] =
            ctx->work.lrk[0][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        ctx->work.lrkn[1][j] =
            ctx->work.lrk[1][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        ctx->work.lrkn[2][j] =
            ctx->work.lrk[2][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        j++;
      }
    }

    lrlr[0] = ctx->SVx[0][max_prn_glo] - (ctx->Ref_pos[0][1] + dx);
    lrlr[1] = ctx->SVy[0][max_prn_glo] - (ctx->Ref_pos[1][1] + dy);
    lrlr[2] = ctx->SVz[0][max_prn_glo] - (ctx->Ref_pos[2][1] + dz);
    lrlnr[0] = lrlr[0] /
               sqrt(lrlr[0] * lrlr[0] + lrlr[1] * lrlr[1] + lrlr[2] * lrlr[2]);
    lrlnr[1] = lrlr[1] /
               sqrt(lrlr[0] * lrlr[0] + lrlr[1] * lrlr[1] + lrlr[2] * lrlr[2]);
    lrlnr[2] = lrlr[2] /
               sqrt(lrlr[0] * lrlr[0] + lrlr[1] * lrlr[1] + lrlr[2] * lrlr[2]);
    for (i = 0; i < ctx->SATndual[rcvn]; i++) {
      prn = ctx->SVndual[rcvn][i];
      if (prn != max_prn_glo && prn <= PRN_MAX_R && prn >= PRN_MIN_R) {
        ctx->work.lrk[0][j] = ctx->SVx[0][prn] - (ctx->Ref_pos[0][1] + dx);
        ctx->work.lrk[1][j] = ctx->SVy[0][prn] - (ctx->Ref_pos[1][1] + dy);
        ctx->work.lrk[2][j] = ctx->SVz[0][prn] - (ctx->Ref_pos[2][1] + dz);
        ctx->work.lrkn[0][j] =
            ctx->work.lrk[0][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        ctx->work.lrkn[1][j] =
            ctx->work.lrk[1][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        ctx->work.lrkn[2][j] =
            ctx->work.lrk[2][j] / sqrt(ctx->work.lrk[0][j] * ctx->work.lrk[0][j] + ctx->work.lrk[1][j] * ctx->work.lrk[1][j] +
                             ctx->work.lrk[2][j] * ctx->work.lrk[2][j]);
        j++;
      }
    }

  }

  double ecef[3] = {0}, t[3] = {0};
  double a, f, b, p, e, oldt, nn;
  double lat_diff, lon_diff, hgt_diff;

  ecef[0] = dx + ctx->Ref_pos[0][1];
  ecef[1] = dy + ctx->Ref_pos[1][1];
  ecef[2] = dz + ctx->Ref_pos[2][1];
  ctx->calc_rtk_GQEBR_F9P_calc_rtk_GQEBR_F9P_lambda_pos[0] = ecef[0];
  ctx->calc_rtk_GQEBR_F9P_calc_rtk_GQEBR_F9P_lambda_pos[1] = ecef[1];
  ctx->calc_rtk_GQEBR_F9P_calc_rtk_GQEBR_F9P_lambda_pos[2] = ecef[2];

  if (s[1] / s[0] >= threshold_ratio) {
    ctx->Fix_pos[0] = ctx->calc_rtk_GQEBR_F9P_calc_rtk_GQEBR_F9P_lambda_pos[0];
    ctx->Fix_pos[1] = ctx->calc_rtk_GQEBR_F9P_calc_rtk_GQEBR_F9P_lambda_pos[1];
    ctx->Fix_pos[2] = ctx->calc_rtk_GQEBR_F9P_calc_rtk_GQEBR_F9P_lambda_pos[2];
  }

  a = 6378137;
  f = 1 / 298.257223563;
  b = a * (1 - f);
  p = sqrt(ecef[0] * ecef[0] + ecef[1] * ecef[1]);
  e = f * (2 - f);
  t[0] = atan(ecef[2] / ((1 - e) * p));
  oldt = 1;
  while (fabs(t[2] - oldt) > 0.000001) {
    oldt = t[2];
    nn = a / sqrt(1 - (e * sin(t[0]) * sin(t[0])));
    t[2] = p / cos(t[0]) - nn;
    t[0] = atan((ecef[2] / p) / ((1 - e * nn / (nn + t[2]))));
  }
  t[1] = 2 * atan(ecef[1] /
                  (ecef[0] + sqrt(ecef[0] * ecef[0] + ecef[1] * ecef[1])));
  t[0] = t[0] * 180 / pi;
  t[1] = t[1] * 180 / pi;

  ctx->RTK_lat = t[0];
  ctx->RTK_lon = t[1];
  ctx->RTK_hgt = t[2];

  lat_diff = (t[0] - ctx->POSrcvlat[0]) * 111319.49;
  lon_diff = (t[1] - ctx->POSrcvlon[0]) * cos(t[0] * pi / 180.0) * 111319.49;
  hgt_diff = t[2] - ctx->POSrcvhgt[0];

  ctx->calc_rtk_GQEBR_F9P_calc_rtk_GQEBR_F9P_s_factor = s[1] / s[0];

  if (det >= 1.00) ctx->calc_rtk_GQEBR_F9P_calc_rtk_GQEBR_F9P_s_factor = 1.0;

  double aaa, bbb, xxx, yyy;
  aaa = ctx->Ref_lat;
  bbb = ctx->Ref_lon;
  xxx = (t[0] - ctx->POSrcvlat[0]) * 111000;
  yyy = (t[1] - ctx->POSrcvlon[0]) * cos(t[0] * pi / 180.0) * 111000;

  ctx->Ratio = ctx->calc_rtk_GQEBR_F9P_calc_rtk_GQEBR_F9P_s_factor;
  result.ratio = ctx->Ratio;

  double nmea_mmm[2], nmea_ssss, nmea_hight, nmea_geoid;
  int stat_flag, nmea_hh, nmea_mm, nmea_ddd[2];

  stat_flag = 4;
  nmea_geoid = 36.209;

  nmea_hh = (int)((ctx->DGPSTIME - 16) / 60 / 60);
  nmea_mm = (int)((ctx->DGPSTIME - 16 - nmea_hh * 60 * 60) / 60);
  nmea_ssss = ctx->DGPSTIME - 16 - nmea_hh * 60 * 60 - nmea_mm * 60;
  for (i = 0; i < 2; i++) {
    nmea_ddd[i] = (int)(t[i]);
    nmea_mmm[i] = (t[i] - (int)(t[i])) * 60;
  }
  nmea_hight = t[2] - nmea_geoid;

  if (ctx->calc_rtk_GQEBR_F9P_calc_rtk_GQEBR_F9P_s_factor >= threshold_ratio) {
    result.quality = CORE_FIXED;
    result.ecef_m[0] = ecef[0];
    result.ecef_m[1] = ecef[1];
    result.ecef_m[2] = ecef[2];
    result.satellite_count = ctx->SATn[rcvn];

    ctx->Sol_flag[2]++;

    ((void)0);

  }

  ctx->Doppler = 5;
  return result;
}
