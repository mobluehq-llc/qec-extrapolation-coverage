# POST HOC sensitivity of the frozen forecasts F1-F5 to the d<=7 reference inputs. Imports the frozen functions of
# blind_forecasts.py unchanged and replaces only load_ref; writes nothing to BLIND_D_FORECASTS.json. Run from code/.
import json, glob, os, numpy as np
import blind_forecasts as BF
R=BF.R
D9=json.load(open(f'{R}/final_check/c_d9_RESULT.json')) if False else None
direct={9:(5.81958762886598e-07,1.73198944499087e-08),11:(4.988e-8,2.44e-9)}
d11=json.load(open(f'{R}/blind_d_d11/out_score_c_d11.json'))
def is_ref():
    return BF.load_ref.__wrapped__() if hasattr(BF.load_ref,'__wrapped__') else None
def load_is():
    # frozen behaviour reproduced: IS only (the direct lookup of the frozen code matched no file)
    T={}
    for f in glob.glob(f'{R}/truth_d*_p*.json'):
        x=json.load(open(f))
        if x['d'] in BF.DS: T[(x['d'],x['p'])]=(x['truth'],x['se'])
    for f in glob.glob(f'{R}/truthextra_d*_p*.json'):
        y=json.load(open(f))
        if y['d'] not in BF.DS: continue
        t,s=T[(y['d'],y['p'])]; w1,w2=1/s**2,1/y['se']**2
        T[(y['d'],y['p'])]=((w1*t+w2*y['truth'])/(w1+w2),(w1+w2)**-.5)
    return T
def load_dir():
    D={}
    for f in glob.glob(f'{R}/direct_d*_p*.json'):
        x=json.load(open(f))
        if x['d'] in BF.DS: D[(x['d'],x['p'])]=(x['k']/x['n'],x['k']**.5/x['n'])
    return D
def key(p): return min(BF.PTAB,key=lambda q:abs(q-p))
def variants():
    T=load_is(); D=load_dir(); out={}
    out['frozen IS']=dict(T)
    I={}
    for k,(t,s) in T.items():
        kk=(k[0],k[1]); 
        if kk in D:
            dv,ds=D[kk]; w1,w2=1/s**2,1/ds**2; t,s=(w1*t+w2*dv)/(w1+w2),(w1+w2)**-.5
        I[kk]=(t,s)
    out['IS + direct (as intended)']=I
    REF=json.load(open(f'{R}/L_d7ref_result.json')); Rf=dict(T)
    for ps,v in REF.items(): Rf[(7,float(ps))]=(v['estimate'],v['se_plain'])
    out['IS, refined d=7']=Rf
    out['direct only (p=1e-3)']={k:v for k,v in D.items() if abs(k[1]-1e-3)<1e-12}
    return out
def err(med,d): return 100*(med/direct[d][0]-1)
CSV=[]
for name,ref in variants().items():
    BF.load_ref=lambda ref=ref: ref
    rng=np.random.default_rng(BF.SEED); F=BF.run_F1_F2_F3(ref,rng)
    if not name.startswith('direct'):
        F['F4'],F['F5']=BF.run_F4_F5(ref,rng)
    row=[]
    for f in sorted(F):
        for d in (9,11):
            x=F[f][f'd{d}']; lo,hi,m=x['block_rate_lo95'],x['block_rate_hi95'],x['block_rate_median']
            hit=lo<=direct[d][0]<=hi
            CSV.append((name,f,d,m,lo,hi,err(m,d),hit,(hi-lo)/2>10*direct[d][1]))
            row.append(f"{f} d{d} {err(m,d):+.1f}% [{lo/direct[d][0]:.3f},{hi/direct[d][0]:.3f}] {'HIT' if hit else 'miss'}")
    print(name,'|',d7:=ref[(7,1e-3)][0],'|','; '.join(row))

import csv
with open(f'{R}/L_forecast_input_sensitivity.csv','w',newline='') as fh:
    w=csv.writer(fh); w.writerow(['inputs','forecast','d','median_block_rate','lo95','hi95','error_pct','interval_contains_direct','vacuous_by_registered_rule'])
    for r in CSV: w.writerow(r)
