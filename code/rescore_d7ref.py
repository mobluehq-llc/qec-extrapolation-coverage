# Registered step (vi) of the d=7 reference refinement: re-score every d=7 cell against the refined references
# (results/L_d7ref_result.json, plain se), same hit rule and exact reference-range extrema as exact_ref_range.py / score_a.py.
# Reads stored fits and predictions only; no simulation. Run from code/.
import json, math, numpy as np
import r4p_bw as B
from coverage_bw import load_reps, fit_all, TARGETS
from analyze_bw import load_truth as lt_bw
from analyze_main import load_truth as lt_w1
R='../results'
REF=json.load(open(f'{R}/L_d7ref_result.json')); KEY={1e-3:'1e-3',1e-4:'1e-4',1e-5:'1e-5',1e-6:'1e-6'}
def kc(A,t): return int(((A[:,1]<=t)&(t<=A[:,2])).sum())
def ext(A,t0,se):
    a,b=t0-1.96*se,t0+1.96*se
    br=np.unique(np.r_[a,b,A[:,1][(A[:,1]>=a)&(A[:,1]<=b)],A[:,2][(A[:,2]>=a)&(A[:,2]<=b)]])
    cand=np.r_[br,(br[:-1]+br[1:])/2]; k=np.array([kc(A,t) for t in cand]); return kc(A,t0),int(k.min()),int(k.max())
def lab(kmin,kmax): return 'below' if kmax<270 else ('above' if kmin>=270 else 'undec')
out={}
def score(tag,L,x_old,x_new):
    o=ext(np.array(L),x_old['truth'],x_old['se']); n=ext(np.array(L),x_new['truth'],x_new['se'])
    out[tag]=dict(old=dict(zip(('k','kmin','kmax'),o),label=lab(o[1],o[2])),new=dict(zip(('k','kmin','kmax'),n),label=lab(n[1],n[2])))
def newT(T):
    N={}
    for (d,p),x in T.items():
        N[(d,p)]=dict(truth=REF[KEY[p]]['estimate'],se=REF[KEY[p]]['se_plain']) if d==7 and p in KEY else x
    return N
T1=lt_w1(); N1=newT(T1); P1=json.load(open(f'{R}/L_amend_gemini_preds.json'))
for key,L in P1.items():
    rc,d,tp,sc=key.split('|')
    if int(d)!=7 or sc!='primary': continue
    score('w1|'+key,L,T1[(7,float(tp))],N1[(7,float(tp))])
T2=lt_bw(); N2=newT(T2); reps=load_reps(f'{R}/fit_bw.json'); pred={}
for rep in reps:
    for tp in TARGETS:
        dd={d:rep[d] for d in B.DS}
        for (rc,d),(mu,var) in fit_all(dd,tp).items():
            sd=np.sqrt(var); pred.setdefault((rc,d,tp),[]).append((np.exp(mu),np.exp(mu-1.96*sd),np.exp(mu+1.96*sd)))
        for (rc,d),v in B.fit_amend(dd,tp).items(): pred.setdefault((rc,d,tp),[]).append(v)
for (rc,d,tp),L in pred.items():
    if d==7: score(f'w2|{rc}|7|{tp}',L,T2[(7,tp)],N2[(7,tp)])
# follow-up (3000 errors) window-2 fits, R1,R2,R3
repsa=load_reps(f'{R}/final_check/fit_a.json'); cells={}
for r in repsa:
    for tp in TARGETS:
        for (rc,d),(mu,var) in fit_all(r,tp).items():
            if rc in('R1','R2','R3') and d==7: sd=math.sqrt(var); cells.setdefault((rc,tp),[]).append((math.exp(mu),math.exp(mu-1.96*sd),math.exp(mu+1.96*sd)))
for (rc,tp),L in cells.items(): score(f'fa|{rc}|7|{tp}',L,T2[(7,tp)],N2[(7,tp)])
out['_refined']={k:dict(est=v['estimate'],se=v['se_plain']) for k,v in REF.items()}
out['_frozen']={str(p):dict(est=T2[(7,p)]['truth'],se=T2[(7,p)]['se']) for p in TARGETS}
json.dump(out,open(f'{R}/L_d7ref_rescore.json','w'),indent=1)
for k in sorted(k for k in out if not k.startswith('_')):
    o,n=out[k]['old'],out[k]['new']; print(k,'old',o['k'],o['kmin'],o['kmax'],o['label'],'| new',n['k'],n['kmin'],n['kmax'],n['label'])
