/* Ported from rtkcore_df 3d5bae1daccf7416353b98a776ff7ed213c5f947: src/gps_qzss_observation.cpp.
 * Equations and branch order retained; state is owned by core_context. */
#include "core_internal.h"
static const double kSpeedOfLightMps = 299792458.0;

double core_gps_qzss_code_bias_m(core_context *ctx, GpsQzssSignalCode signal_code, double tgd_s) {
  switch (signal_code) {
    case CORE_L1CA:
      return kSpeedOfLightMps * tgd_s;
  }
  return 0.0;
}

double core_correct_gps_qzss_code_observation_m(core_context *ctx, double raw_pseudorange_m,
                                           GpsQzssSignalCode signal_code,
                                           double tgd_s) {
  return raw_pseudorange_m - core_gps_qzss_code_bias_m(ctx, signal_code, tgd_s);
}

double core_spp_l1_ca_code_observation_m(core_context *ctx, int prn, double raw_pseudorange_m) {
  if (prn < PRN_MIN_GJ || prn > PRN_MAX_GJ) return raw_pseudorange_m;
  return core_correct_gps_qzss_code_observation_m(ctx,
      raw_pseudorange_m, CORE_L1CA, ctx->Ephe.tgd[prn]);
}
