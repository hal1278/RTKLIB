# Include after setting SRC and RTKCORE_TARGET. NFREQ/system flags must match
# the caller; only the private calculation sources require C99.
RTKCORE_NAMES = calc_direction calc_gps_qzss_satpos gps_qzss_observation \
 calc_iono_model calc_pos calc_pos2 calc_satpos calc_satpos_prev calc_satpos_next \
 calc_tropo calc_velocity choose_sat choose_sat_dual least_square minv newton \
 trans_coordinate trans_xyz_llh w_inverse_float2 core_initialize engine \
 calc_rtk_GQ_F9P calc_rtk_GQB_F9P calc_rtk_GQE_F9P calc_rtk_GQEB_F9P \
 calc_rtk_GQER_F9P calc_rtk_GQEBR_F9P
RTKCORE_OBJS = $(addprefix rtkcore-,$(addsuffix .o,$(RTKCORE_NAMES)))
$(RTKCORE_TARGET): $(RTKCORE_OBJS)
rtkcore-%.o: $(SRC)/rtkcore/%.c $(SRC)/rtkcore/core_internal.h $(SRC)/rtkcore.h $(SRC)/rtklib.h
	$(CC) $(CFLAGS) -std=c99 -ffp-contract=off -c -o $@ $<
