/* Private calculation state; no process-wide mutable data. */
#ifndef RTKCORE_INTERNAL_H
#define RTKCORE_INTERNAL_H
#include <math.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>
#define CORE_PI 3.1415926535898
#define RCVN 2
enum {
PRN_OFF_G = 0,
PRN_RNG_G = 32,
PRN_OFF_J = PRN_OFF_G + PRN_RNG_G,
PRN_RNG_J = 11,
PRN_OFF_E = PRN_OFF_J + PRN_RNG_J,
PRN_RNG_E = 40,
PRN_OFF_C = PRN_OFF_E + PRN_RNG_E,
PRN_RNG_C = 80,
PRN_OFF_I = PRN_OFF_C + PRN_RNG_C,
PRN_RNG_I = 80,
PRN_OFF_R = PRN_OFF_I + PRN_RNG_I,
PRN_RNG_R = 30,
PRN_OFF_S = PRN_OFF_R + PRN_RNG_R,
PRN_RNG_S = 30,
PRN_MIN_G = PRN_OFF_G + 1,
PRN_MAX_G = PRN_OFF_G + PRN_RNG_G,
PRN_MIN_J = PRN_OFF_J + 1,
PRN_MAX_J = PRN_OFF_J + PRN_RNG_J,
PRN_MIN_E = PRN_OFF_E + 1,
PRN_MAX_E = PRN_OFF_E + PRN_RNG_E,
PRN_MIN_C = PRN_OFF_C + 1,
PRN_MAX_C = PRN_OFF_C + PRN_RNG_C,
PRN_MIN_I = PRN_OFF_I + 1,
PRN_MAX_I = PRN_OFF_I + PRN_RNG_I,
PRN_MIN_R = PRN_OFF_R + 1,
PRN_MAX_R = PRN_OFF_R + PRN_RNG_R,
PRN_MIN_S = PRN_OFF_S + 1,
PRN_MAX_S = PRN_OFF_S + PRN_RNG_S,
PRN_MIN_GJ = PRN_MIN_G,
PRN_MAX_GJ = PRN_MAX_J,
PRN_SIZE = PRN_MAX_S + 1
};
#define PRN PRN_SIZE
typedef struct peph {
  int gpsweek[PRN], iode[PRN], accuracy[PRN], prn[PRN], health[PRN], code[PRN],
      pflag[PRN];
  double interval[PRN], gpstime[PRN], toc[PRN], af0[PRN], af1[PRN], af2[PRN],
      crs[PRN], dn[PRN], m0[PRN], cuc[PRN], e[PRN], cus[PRN], roota[PRN],
      toe[PRN], cic[PRN], omega0[PRN], cis[PRN], i0[PRN], crc[PRN], omega[PRN],
      domega0[PRN], di0[PRN], tgd[PRN], iodc[PRN];
  double TauN[PRN], GammaN[PRN], tk[PRN], Xp[PRN], Xv[PRN], Xa[PRN], Yp[PRN],
      Yv[PRN], Ya[PRN], Zp[PRN], Zv[PRN], Za[PRN];
} core_ephe_t;
typedef struct {
  double sqrt_a_sqrt_m;
  double eccentricity;
  double delta_mean_motion_rad_s;
  double mean_anomaly_rad;
  double argument_of_perigee_rad;
  double omega0_rad;
  double omega_dot_rad_s;
  double inclination0_rad;
  double inclination_dot_rad_s;
  double cuc_rad;
  double cus_rad;
  double crc_m;
  double crs_m;
  double cic_rad;
  double cis_rad;
  double toe_s;
  double toc_s;
  double af0_s;
  double af1_s_s;
  double af2_s_s2;
} GpsQzssBroadcastEphemeris;
typedef struct {

  double transmit_x_m;
  double transmit_y_m;
  double transmit_z_m;


  double x_m;
  double y_m;
  double z_m;


  double clock_bias_s;
  double relativistic_correction_s;
  double transmit_time_s;
  double signal_travel_time_s;
  double tk_s;
} GpsQzssSatState;
typedef enum { CORE_INVALID=0, CORE_FIXED=1, CORE_FLOAT=2 } RtkQuality;
typedef enum { CORE_L1CA=0 } GpsQzssSignalCode;
typedef struct { RtkQuality quality; double ecef_m[3]; double ratio; int satellite_count; } RtkSolution;
typedef struct {
  double lrk[PRN][PRN], lrkn[PRN][PRN], aa[PRN][PRN];
  double g[PRN*PRN], gtw[PRN*PRN], g2[PRN*PRN], g3[PRN*PRN];
  double gt[PRN*PRN], w[PRN*PRN], gtwg[PRN*PRN], gtwg_gtw[PRN*PRN], q[PRN*PRN];
} core_workspace;
typedef struct core_context {
int Rinex, prn;
int SATn[RCVN], SVn[RCVN][PRN];
int SATndual[RCVN], SVndual[RCVN][PRN];
int SVpos_flag[RCVN][PRN];
int Iteration;
int Sunday, POS;
int No_rtk, Max_prn;
int LLI[RCVN][PRN], LLI2[RCVN][PRN];
int Sol_flag[3], GPSWEEK;
int Gal_Num, Glo_Num, Gps_Num, Bei_Num;
int Galdual_Num, Glodual_Num, Gpsdual_Num, Beidual_Num;
int MinSvNum;
int Systemflag[5];
int Gflag, Rflag, Jflag, Cflag, Eflag;
int RTK, Doppler;
int Reject_cn[RCVN][PRN];
int Loose_flag, Partial_flag, Skip_prn, RTK_flag, Iter_main;
int Elapsed, SSATndual[RCVN], SSVndual[RCVN][PRN];
int Vel_flag, CountLLI[PRN], Num, Skip_prn_dp;
double Elevation_mask1;
double Threshold_cn, HDOP, VDOP, PDOP, GDOP, TDOP, Ratio_limit;
double Pr1[RCVN][PRN], SPr1[RCVN][PRN], OPr1[RCVN][PRN];
double Cp1[RCVN][PRN];
double Cn1[RCVN][PRN], Dp1[RCVN][PRN];
double Pr2[RCVN][PRN], Cp2[RCVN][PRN], Dp2[RCVN][PRN], Cn2[RCVN][PRN];
double SVx[RCVN][PRN], SVy[RCVN][PRN], SVz[RCVN][PRN];
double SVx_next[RCVN][PRN], SVy_next[RCVN][PRN],
    SVz_next[RCVN][PRN];
double SVx_prev[RCVN][PRN], SVy_prev[RCVN][PRN],
    SVz_prev[RCVN][PRN];
double SV_corrtime[RCVN][PRN], Iono[RCVN][PRN], Tropo[RCVN][PRN];
double SV_omomi[RCVN][PRN];
double GPSTIME, RawGPSTIME, POSx[RCVN], POSy[RCVN], POSz[RCVN];
double POSrcvlat[RCVN], POSrcvlon[RCVN], POSrcvhgt[RCVN],
    POSrcvund[RCVN];
double DGPSTIME, RawDGPSTIME;
double Elevation[RCVN][PRN], Azimuth[RCVN][PRN];
double Ref_pos[3][4];
double Arp[4], Bet[4], Clock[RCVN], Clock5[RCVN], Clock6[RCVN],
    Clock7[RCVN];
double Code_noise, Carrier_noise;
double Interval, BaseRateHz, RoverRateHz, Ref_lon, Ref_lat, Ref_hgt;
double Ratio;
double Clock_ext[RCVN];
double LS_update[3];
double OmomiP[PRN], OmomiC[PRN], OmomiPB[PRN], OmomiCB[PRN],
    OmomiPR[PRN], OmomiCR[PRN], OmomiPRR[PRN], OmomiCRR[PRN];
double OmomiP2[PRN], OmomiC2[PRN];
double GF1[PRN], GF2[PRN];
double Pr1ref[PRN], Cp1ref[PRN], Pr2ref[PRN], Cp2ref[PRN];
double User_lat, User_lon, User_hgt, User_pos[3];
double LeapSecond;
double Correction[PRN];
double Vel[3], Vel_lat, Vel_lon, Vel_hgt, Pre_vel[3];
double DGPS_lat, DGPS_lon, DGPS_hgt, Loose_pos[3], Loose_lat, Loose_lon,
    Loose_hgt;
double RTK_lat, RTK_lon, RTK_hgt;
double Fix_pos[3], DOY, Residual[PRN];
double RTK_latdiff, RTK_londiff, Cp1_prev[PRN];
double Pre_ratio, Vel_pos[3], GNSS_dir;
double Dir_poslv, POSLV_z, POSLV_y, POSLV_x, Speed, POSLV[3], POSLVtime;
double Direction, Speed_lon, Speed_lat, Speed_doppler, ADOP;
double SElevation[RCVN][PRN], Residual_dp[PRN], Alt_thresh;
core_ephe_t Ephe;
int calc_pos_calc_pos_iter_pos;
double calc_pos_calc_pos_pre_clock;
double calc_velocity_calc_velocity_pre_x;
double calc_velocity_calc_velocity_pre_y;
double calc_velocity_calc_velocity_pre_z;
double calc_velocity_calc_velocity_prex;
double calc_velocity_calc_velocity_prey;
double calc_velocity_calc_velocity_prez;
int least_square_least_square_j;
int least_square_least_square_m;
double calc_rtk_GQ_F9P_calc_rtk_GQ_F9P_lambda_pos[3];
double calc_rtk_GQ_F9P_calc_rtk_GQ_F9P_s_factor;
double calc_rtk_GQ_F9P_calc_rtk_GQ_F9P_pre_ratio;
double calc_rtk_GQB_F9P_calc_rtk_GQB_F9P_lambda_pos[3];
double calc_rtk_GQB_F9P_calc_rtk_GQB_F9P_s_factor;
double calc_rtk_GQB_F9P_calc_rtk_GQB_F9P_pre_ratio;
double calc_rtk_GQE_F9P_calc_rtk_GQE_F9P_lambda_pos[3];
double calc_rtk_GQE_F9P_calc_rtk_GQE_F9P_s_factor;
double calc_rtk_GQE_F9P_calc_rtk_GQE_F9P_pre_ratio;
double calc_rtk_GQEB_F9P_calc_rtk_GQEB_F9P_lambda_pos[3];
double calc_rtk_GQEB_F9P_calc_rtk_GQEB_F9P_s_factor;
double calc_rtk_GQEB_F9P_calc_rtk_GQEB_F9P_pre_ratio;
double calc_rtk_GQEB_F9P_calc_rtk_GQEB_F9P_Pre_gpstime;
double calc_rtk_GQER_F9P_calc_rtk_GQER_F9P_lambda_pos[3];
double calc_rtk_GQER_F9P_calc_rtk_GQER_F9P_s_factor;
double calc_rtk_GQER_F9P_calc_rtk_GQER_F9P_pre_ratio;
double calc_rtk_GQEBR_F9P_calc_rtk_GQEBR_F9P_lambda_pos[3];
double calc_rtk_GQEBR_F9P_calc_rtk_GQEBR_F9P_s_factor;
double calc_rtk_GQEBR_F9P_calc_rtk_GQEBR_F9P_pre_ratio;
core_workspace work;
int failed;
int ar_enabled;
int epochs;
double previous_time, previous_velocity[3];
} core_context;
RtkSolution core_calc_rtk_GQB_F9P(core_context *ctx, int rcvn);
RtkSolution core_calc_rtk_GQEBR_F9P(core_context *ctx, int rcvn);
RtkSolution core_calc_rtk_GQEB_F9P(core_context *ctx, int rcvn);
RtkSolution core_calc_rtk_GQER_F9P(core_context *ctx, int rcvn);
RtkSolution core_calc_rtk_GQE_F9P(core_context *ctx, int rcvn);
RtkSolution core_calc_rtk_GQ_F9P(core_context *ctx, int rcvn);
bool core_calc_gps_qzss_sat_state(core_context *ctx, const GpsQzssBroadcastEphemeris* ephemeris,
                             double receive_time_s, double raw_pseudorange_m,
                             GpsQzssSatState* result);
bool core_calc_gps_qzss_satpos(core_context *ctx, int prn, double receive_time_s,
                          double raw_pseudorange_m, GpsQzssSatState* result);
bool core_solve_kepler(core_context *ctx, double mean_anomaly_rad, double eccentricity,
                  double* eccentric_anomaly_rad);
bool core_valid_ephemeris(core_context *ctx, const GpsQzssBroadcastEphemeris* ephemeris);
double core_calc_dop(core_context *ctx, int, int, int[]);
double core_calc_dop2(core_context *ctx, int, int[], int);
double core_clock_polynomial_s(core_context *ctx, const GpsQzssBroadcastEphemeris* ephemeris,
                          double transmit_time_s);
double core_correct_gps_qzss_code_observation_m(core_context *ctx, double raw_pseudorange_m,
                                           GpsQzssSignalCode signal_code,
                                           double tgd_s);
double core_gps_qzss_code_bias_m(core_context *ctx, GpsQzssSignalCode signal_code, double tgd_s);
double core_newton(core_context *ctx, double, double, int);
double core_spp_l1_ca_code_observation_m(core_context *ctx, int prn, double raw_pseudorange_m);
double core_wrap_week_s(core_context *ctx, double delta_s);
int core_minv(core_context *ctx, double[], double, int);
int core_minver(core_context *ctx, double[], double);
int core_seisu(core_context *ctx, double input);
void core_bias(core_context *ctx, double, double, double);
void core_calc_direction(core_context *ctx, int rcvn, int iter);
void core_calc_iono_model(core_context *ctx, int rcvn);
void core_calc_pos(core_context *ctx, int rcvn, int iter_main, int pos);
void core_calc_pos2(core_context *ctx, int rcvn, int iter_main, int pos);
void core_calc_satpos(core_context *ctx, int rcvn);
void core_calc_satpos_next(core_context *ctx, int rcvn);
void core_calc_satpos_prev(core_context *ctx, int rcvn);
void core_calc_tropo(core_context *ctx, int rcvn);
void core_calc_velocity(core_context *ctx, int rcvn);
void core_choose_sat(core_context *ctx, int rcvn, int iter);
void core_choose_sat_dual(core_context *ctx, int rcvn, int iter);
void core_least_square(core_context *ctx, int, double[], int, int);
void core_rotate_for_signal_travel(core_context *ctx, double signal_travel_time_s, double* x_m,
                              double* y_m);
void core_select_sat(core_context *ctx, int[], int);
void core_trans_coordinates(core_context *ctx, int);
void core_trans_xyz_llh(core_context *ctx, double, double, double, double[]);
void core_w_inverse_float2(core_context *ctx, double[], int, int, int, int, int, int);
#endif
