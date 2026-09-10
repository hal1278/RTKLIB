#!/usr/bin/env python3
"""Prepare an isolated HEAD oracle and a C replay test (run inside Nix clang).

No source in the supplied reference repository is changed. The instrumentation
copies the globals at calculation boundaries; original function bodies are kept.
Usage: python3 oracle.py REFERENCE_REPOSITORY TEMPORARY_DIRECTORY
Then build/run the generated oracle using reference AGENTS.md's Nix tasks.
"""
import json
import re
import subprocess
import sys
from pathlib import Path

PIN='3d5bae1daccf7416353b98a776ff7ed213c5f947'
repo=Path(__file__).resolve().parents[2]
reference=Path(sys.argv[1]).resolve()
out=Path(sys.argv[2]).resolve()
assert subprocess.check_output(['git','-C',str(reference),'rev-parse','HEAD'],text=True).strip()==PIN
out.mkdir(parents=True,exist_ok=True)
oracle=out/'oracle'
subprocess.run(['git','clone','--no-hardlinks',str(reference),str(oracle)],check=True)
subprocess.run(['git','-C',str(oracle),'checkout','--detach',PIN],check=True)

def uncomment(s):
    return re.sub(r'"(?:\\.|[^"\\])*"|//[^\n]*|/\*[\s\S]*?\*/',lambda m:' ' if m[0].startswith(('/',)) else m[0],s)

g=uncomment((oracle/'src/global.h').read_text())
fields=[]
for decl in re.findall(r'inline (?!constexpr)([^;]+);',g):
    if decl.startswith(('FILE','nav_t')): continue
    typ,rest=decl.split(None,1)
    for var in rest.split(','):
        var=var.strip(); name=re.match(r'\w+',var)[0]
        size='sizeof('+name+')'
        if '[RCVN]' in var: size='(sizeof('+name+'[0])*2)'
        fields.append((name,size))

names=['calc_direction','calc_iono_model','calc_tropo','choose_sat','choose_sat_dual',
       'calc_pos','calc_pos2','calc_satpos','calc_satpos_prev','calc_satpos_next','calc_velocity',
       'calc_rtk_GQ_F9P','calc_rtk_GQB_F9P','calc_rtk_GQE_F9P','calc_rtk_GQEB_F9P',
       'calc_rtk_GQER_F9P','calc_rtk_GQEBR_F9P']
record=out/'records.bin'
header='#pragma once\n#include <stdlib.h>\n#include "global.h"\ninline FILE *oracle_file=nullptr;\n'
header+='inline void oracle_state() {\n'+''.join('fwrite(&'+n+','+s+',1,oracle_file);\n' for n,s in fields)+'}\n'
header+='inline void oracle_begin(int id,int r) { if (!oracle_file) oracle_file=fopen('+json.dumps(str(record))+',"wb"); if (!oracle_file) abort(); fwrite(&id,sizeof(id),1,oracle_file); fwrite(&r,sizeof(r),1,oracle_file); oracle_state(); }\n'
header+='inline void oracle_end(RtkSolution result) { oracle_state(); fwrite(&result,sizeof(result),1,oracle_file); fflush(oracle_file); }\n'
(oracle/'src/oracle_capture.h').write_text(header)
for idx,name in enumerate(names):
    path=oracle/'src'/f'{name}.cpp'; s=path.read_text()
    pattern=r'(void|RtkSolution) '+name+r'\(([^)]*)\)\s*\{'
    m=re.search(pattern,s); assert m,name
    signature=m[2]; args=[v.strip().split()[-1] for v in signature.split(',')]
    s=s[:m.start()]+s[m.start():].replace(name+'(',name+'_body(',1)
    wrapper='\n'+m[1]+' '+name+'('+signature+') {\nstatic int count=0;\nbool capture=count++<12;\nif (capture) oracle_begin('+str(idx)+',rcvn);\n'
    call=name+'_body('+','.join(args)+');\n'
    if m[1]=='RtkSolution': wrapper+='RtkSolution result='+call
    else: wrapper+=call+'RtkSolution result;\n'
    wrapper+='if (capture) oracle_end(result);\n'
    if m[1]=='RtkSolution': wrapper+='return result;\n'
    wrapper+='}\n'
    path.write_text('#include "oracle_capture.h"\n'+s+wrapper)

read=''
compare=''
for n,s in fields:
    size=s.replace(n,'c->'+n)
    read+='if (fread(&c->'+n+','+size+',1,f)!=1) return 0;\n'
    # Ephemeris is unchanged by most kernels, but contains both ints and doubles.
    # All other fields have homogeneous element types.
    decl=next(d for d in re.findall(r'inline (?!constexpr)([^;]+);',g) if re.search(r'\b'+n+r'\b',d))
    typ=decl.split(None,1)[0]
    if typ=='double':
        tolerance='0.001' if n.startswith(('SVx','SVy','SVz','POSx','POSy','POSz','Fix_pos','Vel_pos','User_pos')) else '0.0001' if n in ['Vel','Pre_vel'] else '1E-6'
        compare+='check_double("'+n+'",(double *)&actual->'+n+',(double *)&expected->'+n+',sizeof(actual->'+n+')/sizeof(double),'+tolerance+');\n'
    else:
        compare+='if (memcmp(&actual->'+n+',&expected->'+n+',sizeof(actual->'+n+'))) mismatch("'+n+'");\n'

test='''#include "rtkcore/core_internal.h"
#include <stdio.h>
void core_initialize(core_context *);
static int failures,record_id,call_id;
static void mismatch(const char *field) { if (failures++<20) fprintf(stderr,"record %d function %d: %s differs\\n",record_id,call_id,field); }
static void check_double(const char *field,const double *a,const double *b,size_t n,double tol) {
  size_t i; for(i=0;i<n;i++) {
    if (isnan(a[i])&&isnan(b[i])) continue;
    if (a[i]==b[i]) continue;
    if (!isfinite(a[i])||!isfinite(b[i])||fabs(a[i]-b[i])>tol+1E-10*fabs(b[i])) { mismatch(field); break; }
  }
}
static int read_state(FILE *f,core_context *c) {
'''+read+'''return 1; }
static void compare_state(core_context *actual,core_context *expected) {
'''+compare+'''}
int main(int argc,char **argv) {
  FILE *f; int r; RtkSolution got,expected_result;
  core_context *c=malloc(sizeof(*c)),*expected=calloc(1,sizeof(*expected));
  if(argc!=2||!c||!expected||!(f=fopen(argv[1],"rb"))) return 2;
  core_initialize(c); c->ar_enabled=1;
  while(fread(&call_id,sizeof(call_id),1,f)==1) {
    record_id++; if(fread(&r,sizeof(r),1,f)!=1||!read_state(f,c)||!read_state(f,expected)||fread(&expected_result,sizeof(expected_result),1,f)!=1) return 3;
    c->failed=0; memset(&c->work,0,sizeof(c->work)); got=(RtkSolution){0};
    switch(call_id) {
'''
for idx,name in enumerate(names):
    args='c,r,1,1' if name in ['calc_pos','calc_pos2'] else 'c,r,1' if name in ['calc_direction','choose_sat','choose_sat_dual'] else 'c,r'
    test+='case '+str(idx)+': '+('got=' if 'calc_rtk_' in name else '')+'core_'+name+'('+args+'); break;\n'
test+='''default: return 4;
    }
    if(c->failed) { fprintf(stderr,"record %d: rejected invalid calculation input\\n",record_id); return 5; }
    compare_state(c,expected);
    if(got.quality!=expected_result.quality||got.satellite_count!=expected_result.satellite_count) mismatch("RTK quality/count");
    check_double("RTK position",got.ecef_m,expected_result.ecef_m,3,0.001);
    check_double("ratio",&got.ratio,&expected_result.ratio,1,1E-6);
  }
  fclose(f); free(c); free(expected);
  printf("%d calculation records, %d differences\\n",record_id,failures);
  return failures?1:0;
}
'''
(out/'replay.c').write_text(test)
print('Prepared',oracle,'and',out/'replay.c')
