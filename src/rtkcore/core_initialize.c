#include "core_internal.h"
void core_initialize(core_context *ctx) {
memset(ctx,0,sizeof(*ctx));
ctx->calc_pos_calc_pos_iter_pos = 1;
ctx->calc_pos_calc_pos_pre_clock = 0;
ctx->calc_velocity_calc_velocity_pre_x = 0;
ctx->calc_velocity_calc_velocity_pre_y = 0;
ctx->calc_velocity_calc_velocity_pre_z = 0;
ctx->calc_velocity_calc_velocity_prex = 0;
ctx->calc_velocity_calc_velocity_prey = 0;
ctx->calc_velocity_calc_velocity_prez = 0;
ctx->least_square_least_square_j = 0;
ctx->least_square_least_square_m = 0;
ctx->calc_rtk_GQ_F9P_calc_rtk_GQ_F9P_s_factor = 0.5;
ctx->calc_rtk_GQ_F9P_calc_rtk_GQ_F9P_pre_ratio = 0;
ctx->calc_rtk_GQB_F9P_calc_rtk_GQB_F9P_s_factor = 0.5;
ctx->calc_rtk_GQB_F9P_calc_rtk_GQB_F9P_pre_ratio = 0;
ctx->calc_rtk_GQE_F9P_calc_rtk_GQE_F9P_s_factor = 0.5;
ctx->calc_rtk_GQE_F9P_calc_rtk_GQE_F9P_pre_ratio = 0;
ctx->calc_rtk_GQEB_F9P_calc_rtk_GQEB_F9P_s_factor = 0.5;
ctx->calc_rtk_GQEB_F9P_calc_rtk_GQEB_F9P_pre_ratio = 0;
ctx->calc_rtk_GQEB_F9P_calc_rtk_GQEB_F9P_Pre_gpstime = 0;
ctx->calc_rtk_GQER_F9P_calc_rtk_GQER_F9P_s_factor = 0.5;
ctx->calc_rtk_GQER_F9P_calc_rtk_GQER_F9P_pre_ratio = 0;
ctx->calc_rtk_GQEBR_F9P_calc_rtk_GQEBR_F9P_s_factor = 0.5;
ctx->calc_rtk_GQEBR_F9P_calc_rtk_GQEBR_F9P_pre_ratio = 0;
}
