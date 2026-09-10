#include "rtkcore.h"
#include "rtkcore/core_internal.h"
#include <assert.h>
#include "callbacks.c"

void core_initialize(core_context *c);

static prcopt_t options(void)
{
    prcopt_t o=prcopt_default;
    o.engine=1; o.mode=PMODE_KINEMA; o.modear=ARMODE_INST;
    o.navsys=SYS_GPS|SYS_QZS|SYS_GAL|SYS_CMP|SYS_GLO;
    return o;
}

static void test_options(void)
{
    prcopt_t o=options(),roundtrip; solopt_t s=solopt_default; filopt_t f={0};
    char msg[128];
    assert(prcopt_default.engine==0);
    assert(o.core_code_noise==0.5&&o.core_phase_noise==0.005&&o.core_interval==0.2);
    assert(rtkcore_validate(&o,msg));
    setsysopts(&o,&s,&f); getsysopts(&roundtrip,NULL,NULL);
    assert(roundtrip.engine==1&&roundtrip.core_cn0==o.core_cn0);
    assert(saveopts("build/options.conf","w","roundtrip",sysopts));
    resetsysopts(); assert(loadopts("build/options.conf",sysopts));
    getsysopts(&roundtrip,NULL,NULL); assert(roundtrip.engine==1);
    o.mode=PMODE_STATIC; assert(!rtkcore_validate(&o,msg));
    o=options(); o.soltype=1; assert(!rtkcore_validate(&o,msg));
    o=options(); o.nf=1; assert(!rtkcore_validate(&o,msg));
    o=options(); o.modear=ARMODE_FIXHOLD; assert(!rtkcore_validate(&o,msg));
    o=options(); o.core_interval=NAN; assert(!rtkcore_validate(&o,msg));
    o=options(); o.navsys=SYS_SBS; assert(!rtkcore_validate(&o,msg));
    o=options(); o.engine=0; o.mode=PMODE_PPP_STATIC; assert(rtkcore_validate(&o,msg));
}

static void test_failures(void)
{
    prcopt_t o=options(); rtk_t a,b; nav_t nav={0}; obsd_t obs[2]={{0}};
    core_context *c=malloc(sizeof(*c)); double singular[4]={1,1,1,1};
    assert(c); core_initialize(c);
    assert(core_minv(c,singular,1E-12,2)!=0&&c->failed);
    core_initialize(c); core_calc_pos(c,0,1,1);
    assert(fabs(c->LS_update[0])>0.001); free(c);
    rtkinit(&a,&o); rtkinit(&b,&o);
    a.sol.stat=SOLQ_FIX; assert(!rtkpos(&a,NULL,0,&nav)); assert(a.sol.stat==SOLQ_NONE);
    obs[0].rcv=1; obs[0].sat=1; obs[0].time=gpst2time(2423,284021.0);
    assert(!rtkpos(&a,obs,1,&nav)); assert(a.core&&a.core!=b.core);
    obs[1]=obs[0]; obs[1].rcv=2; obs[1].time=timeadd(obs[0].time,2.0);
    assert(!rtkpos(&b,obs,2,&nav)); assert(a.core!=b.core);
    assert(strstr(b.errbuf,"age"));
    rtkfree(&a); rtkfree(&b); assert(!a.core&&!b.core);
    rtkfree(&a); rtkinit(&a,&o); assert(!a.core); rtkfree(&a);
}

/* Exercise actual input mapping, independent contexts, missing signals, and
 * restart using a bounded segment of the repository's RINEX dataset. */
static void test_data(void)
{
    const char *dir=getenv("RTKCORE_TEST_DATA");
    obs_t all={0}; nav_t nav={0}; sta_t sta[2]={{0}};
    prcopt_t o=options(); rtk_t a,b,restart,dgnss; obsd_t epoch[MAXOBS*2];
    char path[1024]; int i,j,k,nu,nr,base=-1,base_n=0,epochs=0,valid=0;
    double ep[]={2026,6,17,6,53,40},end[]={2026,6,17,6,53,45};
    double llh[]={35.666334226*D2R,139.792201865*D2R,59.775};
    if (!dir) { puts("real-data tests: set RTKCORE_TEST_DATA to enable"); return; }
    o.ionoopt=IONOOPT_BRDC; o.tropopt=TROPOPT_SAAS; pos2ecef(llh,o.rb);
    strcpy(o.rnxopt[0],"-GL1C -GL2L -JL1C -JL2L -EL1C -EL7Q -CL2I -CL6I -RL1C -RL2P");
    for (i=0;i<2;i++) {
        snprintf(path,sizeof(path),"%s/%s",dir,i?"X5_base.obs":"G5_rov.obs");
        assert(readrnxt(path,i+1,epoch2time(ep),epoch2time(end),0,o.rnxopt[0],&all,&nav,sta+i));
    }
    snprintf(path,sizeof(path),"%s/t04_base.nav",dir);
    assert(readrnxt(path,1,(gtime_t){0},(gtime_t){0},0,"",&all,&nav,NULL));
    sortobs(&all); uniqnav(&nav);
    rtkinit(&a,&o); rtkinit(&b,&o);
    for(i=0;i<all.n;) {
        for(j=i+1;j<all.n&&fabs(timediff(all.data[j].time,all.data[i].time))<DTTOL;j++);
        nu=nr=0;
        for(k=i;k<j;k++) if(all.data[k].rcv==2) { if(!nr) base=k; nr++; }
        if(nr) base_n=nr;
        for(k=i;k<j;k++) if(all.data[k].rcv==1&&nu<MAXOBS) epoch[nu++]=all.data[k];
        if(nu&&base>=0) {
            assert(base_n<=MAXOBS);
            memcpy(epoch+nu,all.data+base,base_n*sizeof(obsd_t));
            int sa=rtkpos(&a,epoch,nu+base_n,&nav);
            int sb=rtkpos(&b,epoch,nu+base_n,&nav);
            assert(sa==sb&&a.sol.stat==b.sol.stat);
            for(k=0;k<6;k++) assert(a.sol.rr[k]==b.sol.rr[k]);
            if(!epochs) {
                rtkinit(&restart,&o); assert(rtkpos(&restart,epoch,nu+base_n,&nav)==sa);
                for(k=0;k<6;k++) assert(a.sol.rr[k]==restart.sol.rr[k]);
                rtkfree(&restart);
            }
            epochs++; valid+=sa;
        }
        i=j;
    }
    assert(epochs>10&&valid>0);
    printf("real-data epochs=%d valid=%d; interleaved contexts identical\n",epochs,valid);
    o.mode=PMODE_DGPS; rtkinit(&dgnss,&o);
    assert(rtkpos(&dgnss,epoch,nu+base_n,&nav));
    assert(dgnss.sol.stat==SOLQ_DGPS); rtkfree(&dgnss);
    o.mode=PMODE_SINGLE;
    sol_t sol={0}; char msg[128];
    assert(rtkcore_point(epoch,nu,&nav,&o,&sol,NULL,NULL,msg));
    for(i=0;i<nu;i++) memset(epoch[i].code,0,sizeof(epoch[i].code));
    assert(!rtkcore_point(epoch,nu,&nav,&o,&sol,NULL,NULL,msg));
    assert(sol.stat==SOLQ_NONE);
    rtkfree(&a); rtkfree(&b); free(all.data); freenav(&nav,0xFF);
}

int main(void)
{
    test_options(); test_failures(); test_data();
    puts("rtkcore engine tests passed"); return 0;
}
