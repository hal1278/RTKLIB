/* Ported from rtkcore_df 3d5bae1daccf7416353b98a776ff7ed213c5f947: src/calc_iono_model.cpp.
 * Equations and branch order retained; state is owned by core_context. */
#include "core_internal.h"
#define rad(x) ((x) * 3.14159265359 / 180)

static const double F1 = 1575420000.0;
static const double B1 = 1561098000.0;

void core_calc_iono_model(core_context *ctx, int rcvn) {
  double earth_centered_angle[PRN];
  double subionospheric_latitud[PRN];
  double subionospheric_longitude[PRN];
  double geomagnetic_latitud[PRN];
  double local_time[PRN];
  double slant_factor[PRN];
  double first_computing[PRN];
  double ionospheric_time[PRN];
  double geodetic_latitud;
  double geodetic_longitud;
  double pai = 3.14159265359;
  double siguma_b;
  double siguma_a;
  double abc;
  int j, i;
  int k;
  double deg_c = pai / 180;

  if (rcvn == 1) {
    geodetic_latitud = ctx->POSrcvlat[rcvn];
    geodetic_longitud = ctx->POSrcvlon[rcvn];
  } else {
    geodetic_latitud = ctx->User_lat;
    geodetic_longitud = ctx->User_lon;
  }

  for (i = 0; i < ctx->SATn[rcvn]; i++) {
    j = ctx->SVn[rcvn][i];
    siguma_b = 0.0;
    siguma_a = 0.0;

    earth_centered_angle[j] =
        (0.0137 / ((ctx->Elevation[rcvn][j] / 180) + 0.11)) - 0.022;

    subionospheric_latitud[j] =
        geodetic_latitud / 180 +
        earth_centered_angle[j] * cos(ctx->Azimuth[rcvn][j] * deg_c);

    if (subionospheric_latitud[j] > 0.416) {
      subionospheric_latitud[j] = 0.416;
    }
    if (subionospheric_latitud[j] < -0.416) {
      subionospheric_latitud[j] = -0.416;
    }

    subionospheric_longitude[j] =
        geodetic_longitud / 180 +
        ((earth_centered_angle[j] * sin(ctx->Azimuth[rcvn][j] * deg_c)) /
         (cos(subionospheric_latitud[j] * 180 * pai / 180)));

    geomagnetic_latitud[j] =
        subionospheric_latitud[j] +
        (0.064 * cos((subionospheric_longitude[j] * 180 * pai / 180 - 1.617)));

    local_time[j] = 4.32 * 10000 * subionospheric_longitude[j] + ctx->GPSTIME;

    while (local_time[j] > 86400) {
      local_time[j] = local_time[j] - 86400;
    }
    while (local_time[j] < 0) {
      local_time[j] = local_time[j] + 86400;
    }

    slant_factor[j] =
        1.0 + 16.0 * pow((0.53 - (ctx->Elevation[rcvn][j] / 180)), 3.0);

    for (k = 0; k <= 3; k++) {
      siguma_b = siguma_b + ctx->Bet[k] * pow(geomagnetic_latitud[j], k);
    }
    if (siguma_b < 72000) {
      siguma_b = 72000;
    }

    first_computing[j] = (2 * pai * (local_time[j] - 50400)) / siguma_b;

    if (fabs(first_computing[j]) >= 1.57) {
      ionospheric_time[j] = slant_factor[j] * (5 * pow(10.0, -9.0));
    } else {
      for (k = 0; k <= 3; k++) {
        siguma_a = siguma_a + ctx->Arp[k] * pow(geomagnetic_latitud[j], k);
      }
      if (siguma_a < 0) {
        siguma_a = 0;
      }

      abc = (1.0 - (pow(first_computing[j], 2.0) / 2.0) +
             (pow(first_computing[j], 4.0) / 24.0));

      ionospheric_time[j] =
          slant_factor[j] * ((5 * pow(10.0, -9.0)) + siguma_a * abc);
    }

    ctx->Iono[rcvn][j] = ionospheric_time[j] * 299792458;

    if (j >= PRN_MIN_C && j <= PRN_MAX_C)
      ctx->Iono[rcvn][j] = ctx->Iono[rcvn][j] * (F1 * F1) / (B1 * B1);

    if (j >= PRN_MIN_R && j < PRN_MIN_S)
      ctx->Iono[rcvn][j] = ctx->Iono[rcvn][j] * (F1 * F1) / (ctx->GF1[j] * ctx->GF1[j]);
  }
}
