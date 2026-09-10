/* rtkcore engine boundary. All observations and navigation inputs are borrowed.
 * See doc/rtkcore.md for supported options and numerical limitations. */
#ifndef RTKCORE_H
#define RTKCORE_H
#include "rtklib.h"
#ifdef __cplusplus
extern "C" {
#endif
int rtkcore_validate(const prcopt_t *opt, char *msg);
int rtkcore_position(rtk_t *rtk, const obsd_t *obs, int n, const nav_t *nav);
int rtkcore_point(const obsd_t *obs, int n, const nav_t *nav,
                 const prcopt_t *opt, sol_t *sol, double *azel,
                 ssat_t *ssat, char *msg);
#ifdef __cplusplus
}
#endif
#endif
