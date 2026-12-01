# FINAL-CHECK (a) scoring: R1 (primary), R2, R3 coverage on the second window with >=3000 errors/point (L/PLAN.md FINAL-CHECK (a)).
# Written and hashed BEFORE it is run. Reuses coverage_bw.fit_all (the recipes of the paper) and analyze_bw.load_truth (IVW references).
# Hit rule over the reference range: for each cell, the hit count is computed EXACTLY at every ln-reference in [t-1.96se, t+1.96se]
# (sweep over interval endpoints); robust-below if max < 270/300, robust-above if min >= 270, else undecided; CP 95% at the centre.
# Verdict (registered): cells R1 x p in {1e-5,1e-6} x d in {3,5,7}: "masking" if robust-below in >=4 of 6; "not masking" if
# robust-above or undecided in >=4 of 6; else "mixed". Also reports R1 median log half-width at p=1e-6 (prediction ~0.38 if masking).
import json,math,numpy as np
from coverage_bw import fit_all,cp,load_reps
from analyze_bw import load_truth
R='../results'; TG=[1e-3,1e-4,1e-5,1e-6]
reps=load_reps(f'{R}/final_check/fit_a.json'); assert len(reps)==300, f'MISMATCH want 300 reps got {len(reps)}'
for r in reps:
    for d in (3,5,7): assert (r[d][0]>=3000).all(), 'MISMATCH k<3000'
T=load_truth(); cells={}
for r in reps:
    for tp in TG:
        for (rc,d),(mu,var) in fit_all(r,tp).items():
            if rc in ('R1','R2','R3'): cells.setdefault((rc,d,tp),[]).append((mu,math.sqrt(var)))
rows=[]
for (rc,d,tp),L in sorted(cells.items()):
    x=T.get((d,tp))
    if x is None: continue
    t,se=x['truth'],x['se']; lo,hi=math.log(t-1.96*se) if t>1.96*se else -1e9, math.log(t+1.96*se); c=math.log(t)
    iv=[(m-1.96*s,m+1.96*s) for m,s in L]
    pts=sorted({lo,hi}|{a for a,b in iv if lo<=a<=hi}|{b for a,b in iv if lo<=b<=hi})
    cnt=[sum(a<=q<=b for a,b in iv) for q in pts]; kmin,kmax=min(cnt),max(cnt); kc=sum(a<=c<=b for a,b in iv)
    lab='robust-below' if kmax<270 else ('robust-above' if kmin>=270 else 'undecided'); l,h=cp(kc,300)
    rows.append(dict(recipe=rc,d=d,target=tp,hits_centre=kc,cov=kc/300,cp_lo=l,cp_hi=h,kmin=kmin,kmax=kmax,label=lab,
        median_log_halfwidth=float(np.median([1.96*s for m,s in L])),median_ratio=float(np.median([math.exp(m)/t for m,s in L]))))
key=[r for r in rows if r['recipe']=='R1' and r['target'] in (1e-5,1e-6)]
nb=sum(r['label']=='robust-below' for r in key); na=len(key)-nb
v='masking' if nb>=4 else ('not masking' if na>=4 else 'mixed')
hw=[r['median_log_halfwidth'] for r in rows if r['recipe']=='R1' and r['target']==1e-6]
out=dict(verdict=v,R1_robust_below_of_6=nb,R1_cells_scored=len(key),R1_median_log_halfwidth_p1e6=hw,rows=rows)
json.dump(out,open(f'{R}/final_check/score_a.json','w'),indent=1,default=float)
print('verdict',v,'robust-below',nb,'of',len(key)); [print(r['recipe'],r['d'],r['target'],r['hits_centre'],r['kmin'],r['kmax'],r['label'],round(r['median_log_halfwidth'],3),round(r['median_ratio'],3)) for r in rows]
