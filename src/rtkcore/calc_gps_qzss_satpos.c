/* Ported from rtkcore_df 3d5bae1daccf7416353b98a776ff7ed213c5f947: src/calc_gps_qzss_satpos.cpp.
 * Equations and branch order retained; state is owned by core_context. */
#include "core_internal.h"
static const double kSpeedOfLightMps = 299792458.0;
static const double kGpsMuM3S2 = 3.986005e14;
static const double kGpsEarthRotationRadS = 7.2921151467e-5;
static const double kGpsWeekS = 604800.0;
static const double kKeplerToleranceRad = 1.0e-14;
static const int kKeplerMaxIterations = 30;
static const double kTransmitTimeToleranceS = 1.0e-13;
static const int kTransmitTimeMaxIterations = 10;

typedef struct {
  double x_m;
  double y_m;
  double z_m;
  double relativistic_correction_s;
  double tk_s;
} OrbitState;

double core_wrap_week_s(core_context *ctx, double delta_s) {
  return remainder(delta_s, kGpsWeekS);
}

bool core_solve_kepler(core_context *ctx, double mean_anomaly_rad, double eccentricity,
                  double* eccentric_anomaly_rad) {
  if (!isfinite(mean_anomaly_rad) || !isfinite(eccentricity) ||
      eccentricity < 0.0 || eccentricity >= 1.0) {
    return false;
  }

  (*eccentric_anomaly_rad) = mean_anomaly_rad;
  for (int iteration = 0; iteration < kKeplerMaxIterations; ++iteration) {
    const double denominator =
        1.0 - eccentricity * cos((*eccentric_anomaly_rad));
    if (!isfinite(denominator) || denominator == 0.0) return false;

    const double update_rad =
        ((*eccentric_anomaly_rad) -
         eccentricity * sin((*eccentric_anomaly_rad)) - mean_anomaly_rad) /
        denominator;
    if (!isfinite(update_rad)) return false;

    (*eccentric_anomaly_rad) -= update_rad;
    if (!isfinite((*eccentric_anomaly_rad))) return false;
    if (fabs(update_rad) <= kKeplerToleranceRad) return true;
  }
  return false;
}

bool core_valid_ephemeris(core_context *ctx, const GpsQzssBroadcastEphemeris* ephemeris) {
  const double values[] = {
      (*ephemeris).sqrt_a_sqrt_m,
      (*ephemeris).eccentricity,
      (*ephemeris).delta_mean_motion_rad_s,
      (*ephemeris).mean_anomaly_rad,
      (*ephemeris).argument_of_perigee_rad,
      (*ephemeris).omega0_rad,
      (*ephemeris).omega_dot_rad_s,
      (*ephemeris).inclination0_rad,
      (*ephemeris).inclination_dot_rad_s,
      (*ephemeris).cuc_rad,
      (*ephemeris).cus_rad,
      (*ephemeris).crc_m,
      (*ephemeris).crs_m,
      (*ephemeris).cic_rad,
      (*ephemeris).cis_rad,
      (*ephemeris).toe_s,
      (*ephemeris).toc_s,
      (*ephemeris).af0_s,
      (*ephemeris).af1_s_s,
      (*ephemeris).af2_s_s2,
  };
  for (unsigned vi = 0; vi < sizeof(values)/sizeof(values[0]); ++vi) {
    double value = values[vi];
    if (!isfinite(value)) return false;
  }
  return (*ephemeris).sqrt_a_sqrt_m > 0.1 && (*ephemeris).eccentricity >= 0.0 &&
         (*ephemeris).eccentricity < 1.0;
}

bool core_evaluate_orbit(core_context *ctx, const GpsQzssBroadcastEphemeris* ephemeris,
                    double transmit_time_s, OrbitState* result) {
  const double semi_major_axis_m =
      (*ephemeris).sqrt_a_sqrt_m * (*ephemeris).sqrt_a_sqrt_m;
  if (!isfinite(semi_major_axis_m) || semi_major_axis_m <= 0.0) {
    return false;
  }

  const double tk_s = core_wrap_week_s(ctx, transmit_time_s - (*ephemeris).toe_s);
  const double mean_motion_rad_s =
      sqrt(kGpsMuM3S2 /
                (semi_major_axis_m * semi_major_axis_m * semi_major_axis_m)) +
      (*ephemeris).delta_mean_motion_rad_s;
  const double mean_anomaly_rad =
      (*ephemeris).mean_anomaly_rad + mean_motion_rad_s * tk_s;

  double eccentric_anomaly_rad = 0.0;
  if (!core_solve_kepler(ctx, mean_anomaly_rad, (*ephemeris).eccentricity,
                    &(eccentric_anomaly_rad))) {
    return false;
  }

  const double sin_e = sin(eccentric_anomaly_rad);
  const double cos_e = cos(eccentric_anomaly_rad);
  const double true_anomaly_rad = atan2(
      sqrt(1.0 - (*ephemeris).eccentricity * (*ephemeris).eccentricity) * sin_e,
      cos_e - (*ephemeris).eccentricity);
  const double uncorrected_argument_rad =
      true_anomaly_rad + (*ephemeris).argument_of_perigee_rad;
  const double twice_argument_rad = 2.0 * uncorrected_argument_rad;

  const double argument_rad = uncorrected_argument_rad +
                              (*ephemeris).cuc_rad * cos(twice_argument_rad) +
                              (*ephemeris).cus_rad * sin(twice_argument_rad);
  const double radius_m =
      semi_major_axis_m * (1.0 - (*ephemeris).eccentricity * cos_e) +
      (*ephemeris).crc_m * cos(twice_argument_rad) +
      (*ephemeris).crs_m * sin(twice_argument_rad);
  const double inclination_rad =
      (*ephemeris).inclination0_rad + (*ephemeris).inclination_dot_rad_s * tk_s +
      (*ephemeris).cic_rad * cos(twice_argument_rad) +
      (*ephemeris).cis_rad * sin(twice_argument_rad);

  const double ascending_node_rad =
      (*ephemeris).omega0_rad +
      ((*ephemeris).omega_dot_rad_s - kGpsEarthRotationRadS) * tk_s -
      kGpsEarthRotationRadS * (*ephemeris).toe_s;
  const double orbital_x_m = radius_m * cos(argument_rad);
  const double orbital_y_m = radius_m * sin(argument_rad);
  const double cos_node = cos(ascending_node_rad);
  const double sin_node = sin(ascending_node_rad);
  const double cos_inclination = cos(inclination_rad);

  const double x_m =
      orbital_x_m * cos_node - orbital_y_m * cos_inclination * sin_node;
  const double y_m =
      orbital_x_m * sin_node + orbital_y_m * cos_inclination * cos_node;
  const double z_m = orbital_y_m * sin(inclination_rad);
  const double relativistic_correction_s =
      -2.0 * sqrt(kGpsMuM3S2) * (*ephemeris).eccentricity *
      (*ephemeris).sqrt_a_sqrt_m * sin_e / (kSpeedOfLightMps * kSpeedOfLightMps);

  if (!isfinite(x_m) || !isfinite(y_m) || !isfinite(z_m) ||
      !isfinite(relativistic_correction_s)) {
    return false;
  }
  (*result) = (OrbitState){x_m, y_m, z_m, relativistic_correction_s, tk_s};
  return true;
}

double core_clock_polynomial_s(core_context *ctx, const GpsQzssBroadcastEphemeris* ephemeris,
                          double transmit_time_s) {
  const double dt_clock_s = core_wrap_week_s(ctx, transmit_time_s - (*ephemeris).toc_s);
  return (*ephemeris).af0_s + (*ephemeris).af1_s_s * dt_clock_s +
         (*ephemeris).af2_s_s2 * dt_clock_s * dt_clock_s;
}

void core_rotate_for_signal_travel(core_context *ctx, double signal_travel_time_s, double* x_m,
                              double* y_m) {
  const double angle_rad = kGpsEarthRotationRadS * signal_travel_time_s;
  const double original_x_m = (*x_m);
  const double original_y_m = (*y_m);
  (*x_m) = cos(angle_rad) * original_x_m + sin(angle_rad) * original_y_m;
  (*y_m) =
      -sin(angle_rad) * original_x_m + cos(angle_rad) * original_y_m;
}

bool core_calc_gps_qzss_sat_state(core_context *ctx, const GpsQzssBroadcastEphemeris* ephemeris,
                             double receive_time_s, double raw_pseudorange_m,
                             GpsQzssSatState* result) {
  if (!core_valid_ephemeris(ctx, &((*ephemeris))) || !isfinite(receive_time_s) ||
      !isfinite(raw_pseudorange_m) || raw_pseudorange_m <= 0.0) {
    return false;
  }

  const double transmit_time_estimate_s =
      receive_time_s - raw_pseudorange_m / kSpeedOfLightMps;
  double transmit_time_s = transmit_time_estimate_s;
  bool time_converged = false;

  for (int iteration = 0; iteration < kTransmitTimeMaxIterations; ++iteration) {
    OrbitState orbit = {0};
    if (!core_evaluate_orbit(ctx, &((*ephemeris)), transmit_time_s, &(orbit))) return false;

    const double clock_bias_s = core_clock_polynomial_s(ctx, &((*ephemeris)), transmit_time_s) +
                                orbit.relativistic_correction_s;
    const double updated_transmit_time_s =
        transmit_time_estimate_s - clock_bias_s;
    if (!isfinite(updated_transmit_time_s)) return false;
    if (fabs(updated_transmit_time_s - transmit_time_s) <=
        kTransmitTimeToleranceS) {
      transmit_time_s = updated_transmit_time_s;
      time_converged = true;
      break;
    }
    transmit_time_s = updated_transmit_time_s;
  }
  if (!time_converged) return false;

  OrbitState orbit = {0};
  if (!core_evaluate_orbit(ctx, &((*ephemeris)), transmit_time_s, &(orbit))) return false;
  const double clock_bias_s = core_clock_polynomial_s(ctx, &((*ephemeris)), transmit_time_s) +
                              orbit.relativistic_correction_s;
  const double signal_travel_time_s =
      core_wrap_week_s(ctx, receive_time_s - transmit_time_s);
  if (!isfinite(clock_bias_s) || !isfinite(signal_travel_time_s) ||
      signal_travel_time_s <= 0.0) {
    return false;
  }

  double reception_x_m = orbit.x_m;
  double reception_y_m = orbit.y_m;
  core_rotate_for_signal_travel(ctx, signal_travel_time_s, &(reception_x_m), &(reception_y_m));
  if (!isfinite(reception_x_m) || !isfinite(reception_y_m)) {
    return false;
  }

  (*result) = (GpsQzssSatState){orbit.x_m,       orbit.y_m,
            orbit.z_m,       reception_x_m,
            reception_y_m,   orbit.z_m,
            clock_bias_s,    orbit.relativistic_correction_s,
            transmit_time_s, signal_travel_time_s,
            orbit.tk_s};
  return true;
}

bool core_calc_gps_qzss_satpos(core_context *ctx, int prn, double receive_time_s,
                          double raw_pseudorange_m, GpsQzssSatState* result) {
  if (prn < PRN_MIN_GJ || prn > PRN_MAX_GJ || ctx->Ephe.health[prn] > 0) {
    return false;
  }

  const GpsQzssBroadcastEphemeris ephemeris = {
      ctx->Ephe.roota[prn], ctx->Ephe.e[prn],      ctx->Ephe.dn[prn],      ctx->Ephe.m0[prn],
      ctx->Ephe.omega[prn], ctx->Ephe.omega0[prn], ctx->Ephe.domega0[prn], ctx->Ephe.i0[prn],
      ctx->Ephe.di0[prn],   ctx->Ephe.cuc[prn],    ctx->Ephe.cus[prn],     ctx->Ephe.crc[prn],
      ctx->Ephe.crs[prn],   ctx->Ephe.cic[prn],    ctx->Ephe.cis[prn],     ctx->Ephe.toe[prn],
      ctx->Ephe.toc[prn],   ctx->Ephe.af0[prn],    ctx->Ephe.af1[prn],     ctx->Ephe.af2[prn],
  };
  return core_calc_gps_qzss_sat_state(ctx, &(ephemeris), receive_time_s, raw_pseudorange_m,
                                 &((*result)));
}
