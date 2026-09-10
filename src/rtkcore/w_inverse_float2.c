/* Ported from rtkcore_df 3d5bae1daccf7416353b98a776ff7ed213c5f947: src/w_inverse_float2.cpp.
 * Equations and branch order retained; state is owned by core_context. */
#include "core_internal.h"
int core_minv(core_context *ctx, double[], double, int);

void core_w_inverse_float2(core_context *ctx, double w1[], int satn, int flag, int nsvg,
                      int nsvb, int nsvc, int nsvr) {
  int i, j, k, l, m, n, prn;
  double eps;

  double std1 = ctx->Carrier_noise;
  double std2 = ctx->Code_noise;
  double std1b = ctx->Carrier_noise;
  double std2b = ctx->Code_noise;
  double std3 = 0.15;

  eps = 1.0e-30;

  for (i = 0; i < satn * 4 * satn * 4; i++) w1[i] = 0;

  int o = 0;
  l = 0;
  m = 0;
  n = 0;
  if (flag == 1) {

    for (i = 0; i < satn * 2 * satn * 2; i++) {
      if ((i + satn * 2 + 1) % (satn * 2 + 1) == 0) {
        if (i < satn * 2 * satn * 2 / 2) {
          w1[i] = 4 * ctx->OmomiC[l];
          l++;
          if (l > nsvg) {
            w1[i] = 4 * ctx->OmomiCB[m];
            m++;
          }

        }
        if (i >= satn * 2 * satn * 2 / 2) {
          w1[i] = 4 * ctx->OmomiP[n];
          n++;
          if (n > nsvg) {
            w1[i] = 4 * ctx->OmomiPB[o];
            o++;
          }

        }
      } else if (i < satn * 2 * satn) {
        for (j = 0; j < satn; j++) {
          if (i < satn + j * satn * 2 && i >= j * satn * 2)
            w1[i] = 2 * std1 * std1;
        }
      } else if (i >= satn * 2 * satn && i < satn * 2 * satn * 2) {
        for (j = 0; j < satn; j++) {
          if (i < satn + (j + satn) * satn * 2 + satn &&
              i >= (j + satn) * satn * 2 + satn)
            w1[i] = 2 * std2 * std2;
        }
      }
    }
  }

  l = 0;
  m = 0;
  if (flag == 2) {

    for (i = 0; i < satn * 4 * satn * 4; i++) {
      if ((i + satn * 4 + 1) % (satn * 4 + 1) == 0) {
        if (i < satn * 4 * satn * 4 / 2) {
          w1[i] = 4 * std1 * std1;

          w1[i] = 4 * ctx->OmomiC[l];
          l++;
          if (l >= nsvg + 1) {
            w1[i] = 4 * ctx->OmomiCB[l - nsvg - 1];
          }
          if (l == satn) l = 0;

        }
        if (i >= satn * 4 * satn * 4 / 2) {
          w1[i] = 4 * std2 * std2;

          w1[i] = 4 * ctx->OmomiP[m];
          m++;
          if (m >= nsvg + 1) {
            w1[i] = 4 * ctx->OmomiPB[m - nsvg - 1];
          }
          if (m == satn) m = 0;

        }
      } else if (i < satn * 4 * satn) {
        for (j = 0; j < satn; j++) {
          if (i < satn + j * satn * 4 && i >= j * satn * 4)
            w1[i] = 2 * std1 * std1;
        }
      } else if (i >= satn * 4 * satn && i < satn * 4 * satn * 2) {
        for (j = 0; j < satn; j++) {
          if (i < satn + (j + satn) * satn * 4 + satn &&
              i >= (j + satn) * satn * 4 + satn)
            w1[i] = 2 * std1 * std1;
        }
      } else if (i >= satn * 4 * satn * 2 && i < satn * 4 * satn * 3) {
        for (j = 0; j < satn; j++) {
          if (i < satn + (j + satn * 2) * satn * 4 + satn + satn &&
              i >= (j + satn * 2) * satn * 4 + satn + satn)
            w1[i] = 2 * std2 * std2;
        }
      } else if (i >= satn * 4 * satn * 3 && i < satn * 4 * satn * 4) {
        for (j = 0; j < satn; j++) {
          if (i < satn + (j + satn * 3) * satn * 4 + satn + satn + satn &&
              i >= (j + satn * 3) * satn * 4 + satn + satn + satn)
            w1[i] = 2 * std2 * std2;
        }
      }
    }
  }

  k = 0;
  l = 0;
  if (flag == 20) {

    for (i = 0; i < satn * 4 * satn * 4; i++) {
      if ((i + satn * 4 + 1) % (satn * 4 + 1) == 0) {
        if (i < satn * 4 * satn * 4 / 2) {
          w1[i] = 4 * std1 * std1;
          w1[i] = 4 * ctx->OmomiC[k];
          k++;
          if (k == satn) k = 0;
        }
        if (i >= satn * 4 * satn * 4 / 2) {
          w1[i] = 4 * std2 * std2;
          w1[i] = 4 * ctx->OmomiP[l];
          l++;
          if (l == satn) l = 0;
        }
      } else if (i < satn * 4 * satn) {
        for (j = 0; j < satn; j++) {
          if (i < satn + j * satn * 4 && i >= j * satn * 4)
            w1[i] = 2 * std1 * std1;
        }
      } else if (i >= satn * 4 * satn && i < satn * 4 * satn * 2) {
        for (j = 0; j < satn; j++) {
          if (i < satn + (j + satn) * satn * 4 + satn &&
              i >= (j + satn) * satn * 4 + satn)
            w1[i] = 2 * std1 * std1;
        }
      } else if (i >= satn * 4 * satn * 2 && i < satn * 4 * satn * 3) {
        for (j = 0; j < satn; j++) {
          if (i < satn + (j + satn * 2) * satn * 4 + satn + satn &&
              i >= (j + satn * 2) * satn * 4 + satn + satn)
            w1[i] = 2 * std2 * std2;
        }
      } else if (i >= satn * 4 * satn * 3 && i < satn * 4 * satn * 4) {
        for (j = 0; j < satn; j++) {
          if (i < satn + (j + satn * 3) * satn * 4 + satn + satn + satn &&
              i >= (j + satn * 3) * satn * 4 + satn + satn + satn)
            w1[i] = 2 * std2 * std2;
        }
      }
    }
  }

  l = 0;
  m = 0;
  if (flag == 22) {
    for (i = 0; i < satn * 4 * satn * 4; i++) {
      if ((i + satn * 4 + 1) % (satn * 4 + 1) == 0) {
        if (i < satn * 4 * satn * 4 / 2) {
          w1[i] = 4 * std1 * std1;

          w1[i] = 4 * ctx->OmomiC[l];
          l++;
          if (l >= nsvg + 1) {
            w1[i] = 4 * ctx->OmomiCB[l - nsvg - 1];
          }
          if (l >= nsvg + nsvc + 1) {
            w1[i] = 4 * ctx->OmomiCR[l - nsvg - nsvc - 1];
          }

          if (l == satn) l = 0;

        }
        if (i >= satn * 4 * satn * 4 / 2) {
          w1[i] = 4 * std2 * std2;

          w1[i] = 4 * ctx->OmomiP[m];
          m++;
          if (m >= nsvg + 1) {
            w1[i] = 4 * ctx->OmomiPB[m - nsvg - 1];
          }
          if (m >= nsvg + nsvc + 1) {
            w1[i] = 4 * ctx->OmomiPR[m - nsvg - nsvc - 1];
          }

          if (m == satn) m = 0;

        }
      } else if (i < satn * 4 * satn) {
        for (j = 0; j < satn; j++) {
          if (i < satn + j * satn * 4 && i >= j * satn * 4)
            w1[i] = 2 * std1 * std1;
        }
      } else if (i >= satn * 4 * satn && i < satn * 4 * satn * 2) {
        for (j = 0; j < satn; j++) {
          if (i < satn + (j + satn) * satn * 4 + satn &&
              i >= (j + satn) * satn * 4 + satn)
            w1[i] = 2 * std1 * std1;
        }
      } else if (i >= satn * 4 * satn * 2 && i < satn * 4 * satn * 3) {
        for (j = 0; j < satn; j++) {
          if (i < satn + (j + satn * 2) * satn * 4 + satn + satn &&
              i >= (j + satn * 2) * satn * 4 + satn + satn)
            w1[i] = 2 * std2 * std2;
        }
      } else if (i >= satn * 4 * satn * 3 && i < satn * 4 * satn * 4) {
        for (j = 0; j < satn; j++) {
          if (i < satn + (j + satn * 3) * satn * 4 + satn + satn + satn &&
              i >= (j + satn * 3) * satn * 4 + satn + satn + satn)
            w1[i] = 2 * std2 * std2;
        }
      }
    }
  }

  l = 0;
  m = 0;
  if (flag == 33) {
    for (i = 0; i < satn * 4 * satn * 4; i++) {
      if ((i + satn * 4 + 1) % (satn * 4 + 1) == 0) {
        if (i < satn * 4 * satn * 4 / 2) {
          w1[i] = 4 * std1 * std1;

          w1[i] = 4 * ctx->OmomiC[l];
          l++;
          if (l >= nsvg + 1) {
            w1[i] = 4 * ctx->OmomiCB[l - nsvg - 1];
          }
          if (l >= nsvg + nsvc + 1) {
            w1[i] = 4 * ctx->OmomiCR[l - nsvg - nsvc - 1];
          }
          if (l >= nsvg + nsvc + nsvb + 1) {
            w1[i] = 4 * ctx->OmomiCRR[l - nsvg - nsvc - nsvb - 1];
          }

          if (l == satn) l = 0;

        }
        if (i >= satn * 4 * satn * 4 / 2) {
          w1[i] = 4 * std2 * std2;

          w1[i] = 4 * ctx->OmomiP[m];
          m++;
          if (m >= nsvg + 1) {
            w1[i] = 4 * ctx->OmomiPB[m - nsvg - 1];
          }
          if (m >= nsvg + nsvc + 1) {
            w1[i] = 4 * ctx->OmomiPR[m - nsvg - nsvc - 1];
          }
          if (m >= nsvg + nsvc + nsvb + 1) {
            w1[i] = 4 * ctx->OmomiPRR[m - nsvg - nsvc - nsvb - 1];
          }

          if (m == satn) m = 0;

        }
      } else if (i < satn * 4 * satn) {
        for (j = 0; j < satn; j++) {
          if (i < satn + j * satn * 4 && i >= j * satn * 4)
            w1[i] = 2 * std1 * std1;
        }
      } else if (i >= satn * 4 * satn && i < satn * 4 * satn * 2) {
        for (j = 0; j < satn; j++) {
          if (i < satn + (j + satn) * satn * 4 + satn &&
              i >= (j + satn) * satn * 4 + satn)
            w1[i] = 2 * std1 * std1;
        }
      } else if (i >= satn * 4 * satn * 2 && i < satn * 4 * satn * 3) {
        for (j = 0; j < satn; j++) {
          if (i < satn + (j + satn * 2) * satn * 4 + satn + satn &&
              i >= (j + satn * 2) * satn * 4 + satn + satn)
            w1[i] = 2 * std2 * std2;
        }
      } else if (i >= satn * 4 * satn * 3 && i < satn * 4 * satn * 4) {
        for (j = 0; j < satn; j++) {
          if (i < satn + (j + satn * 3) * satn * 4 + satn + satn + satn &&
              i >= (j + satn * 3) * satn * 4 + satn + satn + satn)
            w1[i] = 2 * std2 * std2;
        }
      }
    }
  }

  int number = 0;
  if (flag == 2)
    number = satn * 4;
  else if (flag == 1)
    number = satn * 2;
  else if (flag == 3)
    number = satn * 6;
  else if (flag == 22)
    number = satn * 4;
  else if (flag == 33)
    number = satn * 4;
  else if (flag == 20)
    number = satn * 4;

  if (number <= 0) { ctx->failed = 1; return; }
  if (core_minv(ctx, w1, eps, number)) { return; }

}
