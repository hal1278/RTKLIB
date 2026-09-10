/* RTKLIB observation/navigation adapter and per-epoch driver. */
#include "../rtkcore.h"
#include "core_internal.h"

void core_initialize(core_context *ctx);

int rtkcore_validate(const prcopt_t *o, char *msg)
{
    const char *error=NULL;
    if (o->engine==PENGINE_RTKLIB) { msg[0]='\0'; return 1; }
    if (o->engine!=PENGINE_RTKCORE) error="unknown positioning engine";
    else if (o->mode!=PMODE_SINGLE&&o->mode!=PMODE_DGPS&&o->mode!=PMODE_KINEMA)
        error="rtkcore supports single, dgps and kinematic only";
    else if (o->soltype!=0) error="rtkcore requires forward processing";
    else if (o->mode==PMODE_KINEMA&&o->nf!=2) error="rtkcore RTK requires two frequencies";
    else if (o->mode==PMODE_KINEMA&&o->modear!=ARMODE_OFF&&o->modear!=ARMODE_INST)
        error="rtkcore AR supports off and instantaneous only";
    else if (o->sateph!=EPHOPT_BRDC||o->intpref||o->dynamics||o->tidecorr)
        error="rtkcore requires broadcast ephemeris, no interpolation/dynamics/tides";
    else if (o->ionoopt!=IONOOPT_OFF&&o->ionoopt!=IONOOPT_BRDC)
        error="rtkcore ionosphere supports off and broadcast only";
    else if (o->tropopt!=TROPOPT_OFF&&o->tropopt!=TROPOPT_SAAS)
        error="rtkcore troposphere supports off and HEAD model only";
    else if (o->navsys&~(SYS_GPS|SYS_QZS|SYS_GAL|SYS_CMP|SYS_GLO))
        error="rtkcore supports GPS/QZSS/Galileo/BeiDou/GLONASS only";
    else if (!isfinite(o->core_code_noise)||o->core_code_noise<=0.0||
             !isfinite(o->core_phase_noise)||o->core_phase_noise<=0.0||
             !isfinite(o->core_cn0)||o->core_cn0<0.0||
             !isfinite(o->core_interval)||o->core_interval<=0.0||
             !isfinite(o->thresar[0])||o->thresar[0]<=0.0||
             !isfinite(o->maxtdiff)||o->maxtdiff<0.0)
        error="invalid rtkcore noise, C/N0, interval, ratio or maximum age";
    if (error) { snprintf(msg,128,"%s",error); return 0; }
    msg[0]='\0';
    return 1;
}

/* Legacy indexing is deliberately private to the calculation layer. */
static int core_prn(int sat)
{
    int prn,sys=satsys(sat,&prn);
    switch (sys) {
    case SYS_GPS: return prn<=PRN_RNG_G?prn:0;
    case SYS_QZS: prn-=MINPRNQZS-1; return prn<=PRN_RNG_J?PRN_OFF_J+prn:0;
    case SYS_GAL: return prn<=PRN_RNG_E?PRN_OFF_E+prn:0;
    case SYS_CMP: return prn<=PRN_RNG_C?PRN_OFF_C+prn:0;
    case SYS_GLO: return prn<=PRN_RNG_R?PRN_OFF_R+prn:0;
    }
    return 0;
}

static double seconds(core_context *ctx, gtime_t t)
{
    return timediff(t,gpst2time(ctx->GPSWEEK,0.0));
}

static void configure(core_context *c, const prcopt_t *o)
{
    c->Elevation_mask1=o->elmin*R2D;
    c->Threshold_cn=o->core_cn0;
    c->Ratio_limit=o->thresar[0];
    c->Carrier_noise=o->core_phase_noise;
    c->Interval=o->core_interval;
    c->Gflag=!!(o->navsys&SYS_GPS); c->Jflag=!!(o->navsys&SYS_QZS);
    c->Eflag=!!(o->navsys&SYS_GAL); c->Cflag=!!(o->navsys&SYS_CMP);
    c->Rflag=!!(o->navsys&SYS_GLO);
    c->Doppler=1;
    c->ar_enabled=o->modear!=ARMODE_OFF;
    c->ADOP=0.5; c->Alt_thresh=0.5;
    /* HEAD's coefficients, including its fixed ionosphere model. */
    c->Arp[0]=1.3411E-08; c->Arp[1]=-4.8993E-09;
    c->Arp[2]=-3.2170E-07; c->Arp[3]=-5.7500E-07;
    c->Bet[0]=1.1419E+05; c->Bet[1]=-1.4480E+05;
    c->Bet[2]=-6.0313E+05; c->Bet[3]=-2.0756E+05;
}

static void origin(core_context *c, const double *xyz)
{
    double llh[3]; int r,k;
    ecef2pos(xyz,llh);
    for (r=0;r<2;r++) {
        c->POSrcvlat[r]=llh[0]*R2D; c->POSrcvlon[r]=llh[1]*R2D;
        c->POSrcvhgt[r]=llh[2];
        for (k=0;k<3;k++) c->Ref_pos[k][r]=xyz[k];
    }
    c->User_lat=llh[0]*R2D; c->User_lon=llh[1]*R2D; c->User_hgt=llh[2];
    memcpy(c->User_pos,xyz,3*sizeof(double));
}

static void navigation(core_context *c, const nav_t *nav, gtime_t time)
{
    int i,p,sys; double dt,best[PRN];
    core_ephe_t *d=&c->Ephe;
    memset(d,0,sizeof(*d));
    for (p=0;p<PRN;p++) best[p]=1E99;
    for (i=0;i<nav->n;i++) {
        const eph_t *e=nav->eph+i;
        if (!(p=core_prn(e->sat))) continue;
        sys=satsys(e->sat,NULL);
        dt=fabs(timediff(time,e->toe));
        if (dt>7200.0||dt>=best[p]||e->A<=0.0||e->e<0.0||e->e>=1.0) continue;
        best[p]=dt;
        d->roota[p]=sqrt(e->A); d->e[p]=e->e; d->dn[p]=e->deln;
        d->m0[p]=e->M0; d->omega[p]=e->omg; d->omega0[p]=e->OMG0;
        d->domega0[p]=e->OMGd; d->i0[p]=e->i0; d->di0[p]=e->idot;
        d->cuc[p]=e->cuc; d->cus[p]=e->cus; d->crc[p]=e->crc;
        d->crs[p]=e->crs; d->cic[p]=e->cic; d->cis[p]=e->cis;
        d->toe[p]=seconds(c,e->toe)-(sys==SYS_CMP?14.0:0.0);
        d->toc[p]=seconds(c,e->toc)-(sys==SYS_CMP?14.0:0.0);
        d->af0[p]=e->f0; d->af1[p]=e->f1; d->af2[p]=e->f2;
        d->health[p]=e->svh; d->tgd[p]=e->tgd[0]; d->iode[p]=e->iode;
    }
    c->LeapSecond=timediff(time,gpst2utc(time));
    for (i=0;i<nav->ng;i++) {
        const geph_t *g=nav->geph+i;
        if (!(p=core_prn(g->sat))) continue;
        dt=fabs(timediff(time,g->toe));
        if (dt>7200.0||dt>=best[p]||g->frq < -7||g->frq>6) continue;
        best[p]=dt; d->roota[p]=1.0; d->health[p]=g->svh;
        d->toc[p]=seconds(c,gpst2utc(g->toe));
        d->TauN[p]=-g->taun; d->GammaN[p]=g->gamn;
        d->Xp[p]=g->pos[0]; d->Yp[p]=g->pos[1]; d->Zp[p]=g->pos[2];
        d->Xv[p]=g->vel[0]; d->Yv[p]=g->vel[1]; d->Zv[p]=g->vel[2];
        d->Xa[p]=g->acc[0]; d->Ya[p]=g->acc[1]; d->Za[p]=g->acc[2];
        c->GF1[p]=FREQ1_GLO+DFRQ1_GLO*g->frq;
        c->GF2[p]=FREQ2_GLO+DFRQ2_GLO*g->frq;
    }
}

static int signal_slot(const obsd_t *o, int second)
{
    int sys=satsys(o->sat,NULL),j; unsigned char code;
    if (!second) code=sys==SYS_CMP?CODE_L2I:CODE_L1C;
    else if (sys==SYS_GAL) code=CODE_L7Q;
    else if (sys==SYS_CMP) code=CODE_L6I;
    else if (sys==SYS_GLO) code=CODE_L2P;
    else code=CODE_L2L;
    for (j=0;j<NFREQ+NEXOBS;j++) if (o->code[j]==code) return j;
    return -1;
}

static int observations(core_context *c, const obsd_t *obs, int n, int r,
                        const prcopt_t *opt)
{
    int i,j,k,p,seen[PRN]={0};
    c->SATn[r]=c->SATndual[r]=0;
    memset(c->Pr1[r],0,sizeof(c->Pr1[r])); memset(c->Pr2[r],0,sizeof(c->Pr2[r]));
    memset(c->Cp1[r],0,sizeof(c->Cp1[r])); memset(c->Cp2[r],0,sizeof(c->Cp2[r]));
    memset(c->Dp1[r],0,sizeof(c->Dp1[r])); memset(c->Dp2[r],0,sizeof(c->Dp2[r]));
    memset(c->Cn1[r],0,sizeof(c->Cn1[r])); memset(c->Cn2[r],0,sizeof(c->Cn2[r]));
    memset(c->LLI[r],0,sizeof(c->LLI[r])); memset(c->LLI2[r],0,sizeof(c->LLI2[r]));
    for (i=0;i<n;i++) {
        if (!(p=core_prn(obs[i].sat))||seen[p]||
            !(satsys(obs[i].sat,NULL)&opt->navsys)||opt->exsats[obs[i].sat-1]==1||
            c->Ephe.roota[p]<=0.1||c->Ephe.health[p]) continue;
        if ((j=signal_slot(obs+i,0))<0) continue;
        if (!isfinite(obs[i].P[j])||obs[i].P[j]<=1.0||
            !isfinite(obs[i].L[j])||!isfinite(obs[i].D[j])) continue;
        if (c->SATn[r]>=60) { c->failed=1; return 0; }
        seen[p]=1;
        c->SVn[r][c->SATn[r]++]=p;
        c->Pr1[r][p]=obs[i].P[j]; c->Cp1[r][p]=obs[i].L[j];
        c->Dp1[r][p]=obs[i].D[j]; c->Cn1[r][p]=obs[i].SNR[j]*SNR_UNIT;
        c->LLI[r][p]=obs[i].LLI[j];
        if ((k=signal_slot(obs+i,1))<0||!isfinite(obs[i].P[k])||obs[i].P[k]<=1.0||
            !isfinite(obs[i].L[k])||fabs(obs[i].L[k])<=1.0||!isfinite(obs[i].D[k])) continue;
        c->SVndual[r][c->SATndual[r]++]=p;
        c->Pr2[r][p]=obs[i].P[k]; c->Cp2[r][p]=obs[i].L[k];
        c->Dp2[r][p]=obs[i].D[k]; c->Cn2[r][p]=obs[i].SNR[k]*SNR_UNIT;
        c->LLI2[r][p]=obs[i].LLI[k];
    }
    if (!r) for (p=1;p<PRN;p++) if (!seen[p]) c->CountLLI[p]=0;
    return c->SATn[r]>0;
}

static void counts(core_context *c)
{
    c->Gps_Num=c->Gal_Num=c->Bei_Num=c->Glo_Num=0;
    c->Gpsdual_Num=c->Galdual_Num=c->Beidual_Num=c->Glodual_Num=0;
}

static void geometry(core_context *c, int r, const prcopt_t *opt)
{
    core_calc_satpos(c,r);
    core_calc_direction(c,r,c->epochs+1);
    core_calc_iono_model(c,r); core_calc_tropo(c,r);
    if (opt->ionoopt==IONOOPT_OFF) memset(c->Iono[r],0,sizeof(c->Iono[r]));
    if (opt->tropopt==TROPOPT_OFF) memset(c->Tropo[r],0,sizeof(c->Tropo[r]));
}

static int converged(core_context *c)
{
    int i;
    if (c->failed) return 0;
    for (i=0;i<3;i++) if (!isfinite(c->LS_update[i])||fabs(c->LS_update[i])>0.001) return 0;
    return 1;
}

static int solve_epoch(core_context *c, int r, int velocity)
{
    core_calc_pos(c,r,c->epochs+1,1);
    if (!converged(c)) return 0;
    core_calc_satpos(c,r);
    if (velocity) { core_calc_satpos_prev(c,r); core_calc_satpos_next(c,r); }
    core_calc_pos2(c,r,c->epochs+1,1);
    if (!converged(c)) return 0;
    if (velocity) core_calc_velocity(c,r);
    return !c->failed&&isfinite(c->POSx[r])&&isfinite(c->POSy[r])&&isfinite(c->POSz[r]);
}

static void select_result(RtkSolution *selected, RtkSolution candidate)
{
    if (selected->quality==CORE_FIXED) return;
    if (candidate.quality==CORE_FIXED||
        (candidate.quality==CORE_FLOAT&&selected->quality==CORE_INVALID)) *selected=candidate;
}

static RtkSolution relative(core_context *c, const prcopt_t *opt)
{
    RtkSolution selected={0},candidate;
    int i,p,group; double dt=c->DGPSTIME-c->previous_time,noise;
    int exclude[6]={0,SYS_GLO,SYS_CMP,SYS_CMP|SYS_GLO,SYS_GAL|SYS_GLO,SYS_GAL|SYS_CMP|SYS_GLO};
    if (c->epochs) {
        if (c->Pre_ratio>=c->Ratio_limit) {
            c->Elapsed=0;
            for (i=0;i<3;i++) c->Vel_pos[i]=c->Fix_pos[i]+(c->previous_velocity[i]+c->Vel[i])*dt/2.0;
        } else {
            c->Elapsed++;
            if (c->Vel_flag&&c->Elapsed<=30) {
                for (i=0;i<3;i++) c->Vel_pos[i]+=(c->previous_velocity[i]+c->Vel[i])*dt/2.0;
            } else {
                c->Vel_pos[0]=c->POSx[0]; c->Vel_pos[1]=c->POSy[0]; c->Vel_pos[2]=c->POSz[0];
            }
        }
    } else { c->Vel_pos[0]=c->POSx[0]; c->Vel_pos[1]=c->POSy[0]; c->Vel_pos[2]=c->POSz[0]; }
    noise=c->Pre_ratio>=c->Ratio_limit?0.01:fmin(0.5,0.01+c->Elapsed*0.02);
    if (!c->epochs||c->Elapsed>30) noise=opt->core_code_noise;
    c->SSATndual[0]=c->SATndual[0];
    memcpy(c->SSVndual[0],c->SVndual[0],sizeof(c->SVndual[0]));
    memcpy(c->SElevation[0],c->Elevation[0],sizeof(c->Elevation[0]));
    c->Ratio=0;
    for (group=0;group<6&&c->Ratio<c->Ratio_limit;group++) {
        int mask=exclude[group];
        if (!opt->glomodear) mask|=SYS_GLO;
        if (!opt->bdsmodear) mask|=SYS_CMP;
        c->SATndual[0]=c->SSATndual[0];
        memcpy(c->SVndual[0],c->SSVndual[0],sizeof(c->SVndual[0]));
        memcpy(c->Elevation[0],c->SElevation[0],sizeof(c->Elevation[0]));
        for (p=PRN_MIN_E;p<=PRN_MAX_R;p++) {
            int sys=p<=PRN_MAX_E?SYS_GAL:p<=PRN_MAX_C?SYS_CMP:SYS_GLO;
            if (mask&sys) c->Elevation[0][p]=0;
        }
        counts(c); core_choose_sat_dual(c,0,c->epochs+1);
        c->Code_noise=group==0?opt->core_code_noise:noise;
        memset(&c->work,0,sizeof(c->work));
        candidate=(RtkSolution){0};
        if (group==0&&c->SATndual[0]>=8&&c->Gpsdual_Num>=2&&c->Galdual_Num>=2&&c->Beidual_Num>=2&&c->Glodual_Num>=2)
            candidate=core_calc_rtk_GQEBR_F9P(c,0);
        if (group==1&&c->SATndual[0]>=7&&c->Gpsdual_Num>=2&&c->Galdual_Num>=2&&c->Beidual_Num>=2&&!c->Glodual_Num)
            candidate=core_calc_rtk_GQEB_F9P(c,0);
        if (group==2&&c->SATndual[0]>=7&&c->Gpsdual_Num>=2&&c->Galdual_Num>=2&&!c->Beidual_Num&&c->Glodual_Num>=2)
            candidate=core_calc_rtk_GQER_F9P(c,0);
        if (group==3&&c->SATndual[0]>=6&&c->Gpsdual_Num>=2&&c->Galdual_Num>=2&&!c->Beidual_Num&&!c->Glodual_Num)
            candidate=core_calc_rtk_GQE_F9P(c,0);
        if (group==4&&c->SATndual[0]>=6&&c->Gpsdual_Num>=2&&!c->Galdual_Num&&c->Beidual_Num>=2&&!c->Glodual_Num)
            candidate=core_calc_rtk_GQB_F9P(c,0);
        if (group==5&&c->SATndual[0]>=5&&c->Gpsdual_Num>=2&&!c->Galdual_Num&&!c->Beidual_Num&&!c->Glodual_Num)
            candidate=core_calc_rtk_GQ_F9P(c,0);
        if (c->failed) { c->Ratio=0; c->failed=0; continue; }
        if (isfinite(candidate.ratio)&&isfinite(candidate.ecef_m[0])&&isfinite(candidate.ecef_m[1])&&isfinite(candidate.ecef_m[2]))
            select_result(&selected,candidate);
    }
    return selected;
}

static int fail(rtk_t *rtk, const char *message)
{
    rtk->sol.stat=SOLQ_NONE;
    if (rtk->core) core_initialize(rtk->core);
    rtk->neb=snprintf(rtk->errbuf,MAXERRMSG,"rtkcore: %s\n",message);
    trace(2,"%s",rtk->errbuf);
    return 0;
}

int rtkcore_position(rtk_t *rtk, const obsd_t *obs, int n, const nav_t *nav)
{
    core_context *c=rtk->core;
    const prcopt_t *o=&rtk->opt;
    int nu=0,nr=0,i,p,rcv; double ep[6],xyz[3],age=0.0;
    gtime_t time; char msg[128]; RtkSolution chosen={0};
    memset(&rtk->sol,0,sizeof(rtk->sol));
    memset(rtk->ssat,0,sizeof(rtk->ssat));
    if (!rtkcore_validate(o,msg)) return fail(rtk,msg);
    if (!obs||!nav||n<=0||n>MAXOBS*2) return fail(rtk,"invalid observation count");
    while (nu<n&&obs[nu].rcv==1) nu++;
    while (nu+nr<n&&obs[nu+nr].rcv==2) nr++;
    if (!nu||nu+nr!=n) return fail(rtk,"observations must be ordered rover then base");
    time=obs[0].time; rtk->sol.time=time;
    for (i=0;i<n;i++) if (fabs(timediff(obs[i].time,obs[i<nu?0:nu].time))>DTTOL)
        return fail(rtk,"mixed epochs within one receiver");
    if (!c) {
        if (!(c=malloc(sizeof(*c)))) return fail(rtk,"cannot allocate calculation state");
        core_initialize(c); rtk->core=c;
    }
    if (!c->epochs) time2gpst(time,&c->GPSWEEK);
    configure(c,o); c->failed=0;
    if (c->epochs&&seconds(c,time)<=c->previous_time) return fail(rtk,"non-increasing epoch; reinitialize engine");
    c->RawDGPSTIME=c->DGPSTIME=seconds(c,time);
    time2epoch(time,ep); c->DOY=(ep[1]-1)*30.4+ep[2];
    c->Vel_flag=0; memset(c->Vel,0,sizeof(c->Vel));
    if (o->mode!=PMODE_SINGLE) {
        if (!nr) return fail(rtk,"no base observations");
        age=timediff(time,obs[nu].time);
        if (age < -DTTOL||age>o->maxtdiff) return fail(rtk,"base observation age outside supported interval");
        for (i=0;i<3;i++) {
            if (o->refpos<=POSOPT_RINEX) rtk->rb[i]=o->rb[i];
            xyz[i]=rtk->rb[i];
        }
        if (!isfinite(norm(xyz,3))||norm(xyz,3)<1E6) return fail(rtk,"base ECEF position is required");
        if (!c->epochs) origin(c,xyz);
        c->RawGPSTIME=c->GPSTIME=seconds(c,obs[nu].time);
        navigation(c,nav,obs[nu].time);
        if (!observations(c,obs+nu,nr,1,o)) return fail(rtk,"no usable base signals or capacity exceeded");
        c->POS=1; geometry(c,1,o); counts(c);
        core_choose_sat(c,1,c->epochs+1); core_choose_sat_dual(c,1,c->epochs+1);
        if (c->SATn[1]<c->MinSvNum||!solve_epoch(c,1,0)) return fail(rtk,"base point positioning failed");
        for (i=0;i<c->SATn[1];i++) {
            double dx,dy,dz;
            p=c->SVn[1][i]; dx=c->SVx[1][p]-xyz[0]; dy=c->SVy[1][p]-xyz[1]; dz=c->SVz[1][p]-xyz[2];
            c->Correction[p]=sqrt(dx*dx+dy*dy+dz*dz)-(c->Pr1[1][p]+c->SV_corrtime[1][p]);
        }
        rcv=0;
    } else {
        c->GPSTIME=c->DGPSTIME;
        navigation(c,nav,time); rcv=1;
        if (norm(o->ru,3)>1E6) origin(c,o->ru);
    }
    if (!observations(c,obs,nu,rcv,o)) return fail(rtk,"no usable rover signals or capacity exceeded");
    c->POS=o->mode==PMODE_SINGLE?1:2;
    geometry(c,rcv,o); counts(c);
    if (!rcv) for (i=0;i<c->SATn[0];i++) {
        p=c->SVn[0][i];
        if (c->Elevation[0][p]<=c->Elevation_mask1||c->Cn1[0][p]<=c->Threshold_cn||
            fabs(c->Cp1[0][p])<=1.0) c->CountLLI[p]=0;
        else c->CountLLI[p]++;
    }
    /* SPP has no base origin: bootstrap the HEAD least-squares solver once. */
    if (o->mode==PMODE_SINGLE&&norm(c->User_pos,3)<1E6) {
        int systems=0;
        for (i=0;i<c->SATn[1];i++) { p=c->SVn[1][i]; systems|=p<=PRN_MAX_GJ?1:p<=PRN_MAX_E?2:p<=PRN_MAX_C?4:8; }
        c->MinSvNum=3; for (i=0;i<4;i++) c->MinSvNum+=(systems>>i)&1;
        if (!solve_epoch(c,1,0)) return fail(rtk,"single point initialization failed");
        xyz[0]=c->POSx[1]; xyz[1]=c->POSy[1]; xyz[2]=c->POSz[1]; origin(c,xyz);
        c->GPSTIME=c->RawDGPSTIME;
        observations(c,obs,nu,1,o); geometry(c,1,o);
    }
    core_choose_sat(c,rcv,c->epochs+1); core_choose_sat_dual(c,rcv,c->epochs+1);
    if (!rcv) c->MinSvNum=4;
    if (c->SATn[rcv]<(rcv?c->MinSvNum:5)||(!rcv&&c->Gps_Num<1)||!solve_epoch(c,rcv,!rcv))
        return fail(rtk,"rover point positioning failed");
    rtk->sol.rr[0]=c->POSx[rcv]; rtk->sol.rr[1]=c->POSy[rcv]; rtk->sol.rr[2]=c->POSz[rcv];
    rtk->sol.stat=rcv?SOLQ_SINGLE:SOLQ_DGPS;
    rtk->sol.ns=c->SATn[rcv];
    if (o->mode==PMODE_KINEMA) {
        chosen=relative(c,o);
        if (chosen.quality) {
            memcpy(rtk->sol.rr,chosen.ecef_m,sizeof(chosen.ecef_m));
            rtk->sol.stat=chosen.quality==CORE_FIXED?SOLQ_FIX:SOLQ_FLOAT;
            rtk->sol.ratio=(float)chosen.ratio; rtk->sol.ns=chosen.satellite_count;
        }
    }
    for (i=0;i<3;i++) if (isfinite(c->Vel[i])) rtk->sol.rr[i+3]=c->Vel[i];
    for (i=0;i<3;i++) {
        if (i<rtk->nx) rtk->x[i]=rtk->sol.rr[i];
        if (i<rtk->na) rtk->xa[i]=rtk->sol.rr[i];
    }
    rtk->sol.dtr[0]=c->Clock_ext[rcv]/CLIGHT;
    rtk->sol.age=(float)age;
    rtk->sol.time=timeadd(time,-c->Clock_ext[rcv]/CLIGHT);
    rtk->tt=c->epochs?seconds(c,time)-c->previous_time:0.0;
    for (i=0;i<nu;i++) if ((p=core_prn(obs[i].sat))&&c->Pr1[rcv][p]>1.0) {
        int j=obs[i].sat-1;
        rtk->ssat[j].sys=satsys(obs[i].sat,NULL);
        rtk->ssat[j].vs=1;
        rtk->ssat[j].vsat[0]=1;
        if (c->Pr2[rcv][p]>1.0) rtk->ssat[j].vsat[1]=1;
        rtk->ssat[j].azel[0]=c->Azimuth[rcv][p]*D2R;
        rtk->ssat[j].azel[1]=c->Elevation[rcv][p]*D2R;
        memcpy(rtk->ssat[j].snr,obs[i].SNR,sizeof(rtk->ssat[j].snr));
    }
    c->Pre_ratio=c->Ratio; c->previous_time=seconds(c,time);
    memcpy(c->previous_velocity,c->Vel,sizeof(c->Vel)); c->epochs++;
    rtk->nfix=rtk->sol.stat==SOLQ_FIX?rtk->nfix+1:0;
    return 1;
}

int rtkcore_point(const obsd_t *obs, int n, const nav_t *nav,
                 const prcopt_t *opt, sol_t *sol, double *azel,
                 ssat_t *ssat, char *msg)
{
    rtk_t r={0}; obsd_t copy[MAXOBS]; int i,ok;
    if (!obs||n<=0||n>MAXOBS) { strcpy(msg,"invalid observation count"); sol->stat=SOLQ_NONE; return 0; }
    r.opt=*opt; r.opt.mode=PMODE_SINGLE;
    if (norm(sol->rr,3)>1E6) memcpy(r.opt.ru,sol->rr,3*sizeof(double));
    for (i=0;i<n;i++) { copy[i]=obs[i]; copy[i].rcv=1; }
    ok=rtkcore_position(&r,copy,n,nav); *sol=r.sol;
    if (ssat) memcpy(ssat,r.ssat,sizeof(r.ssat));
    if (azel) for (i=0;i<n;i++) memcpy(azel+2*i,r.ssat[copy[i].sat-1].azel,2*sizeof(double));
    snprintf(msg,128,"%.127s",ok?"":r.errbuf);
    free(r.core);
    return ok;
}
