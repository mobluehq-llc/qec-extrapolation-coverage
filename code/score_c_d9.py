# FINAL-CHECK (c) d=9 scoring (L/PLAN.md FINAL-CHECK (c) + BLIND-D hit/miss rules). Written and hashed BEFORE it is run.
# Inputs: results/BLIND_D_FORECASTS.json (frozen, sha 375b5970...), results/final_check/c_d9_RESULT.json (sha 1eb9ae48...).
# Per forecast F1-F5 at d=9: signed log error ln(median/direct), HIT iff direct in [lo95,hi95], VACUOUS iff (hi-lo)/2 > 10*se_direct,
# point-within-25% for F1, F2 (the registered prediction). No pooling. One cell, so no coverage claim.
import json,hashlib,math
R='../results'
F=json.load(open(f'{R}/BLIND_D_FORECASTS.json')); D=json.load(open(f'{R}/final_check/c_d9_RESULT.json'))
k,n=D['errors'],D['shots']; assert D['d']==9 and abs(D['p']-1e-3)<1e-12 and k>=1000, 'MISMATCH design'
rate=k/n; se=math.sqrt(k)/n
out={'inputs':{f:hashlib.sha256(open(f'{R}/{p}','rb').read()).hexdigest() for f,p in (('forecasts','BLIND_D_FORECASTS.json'),('direct','final_check/c_d9_RESULT.json'))},
     'direct':{'errors':k,'shots':n,'rate':rate,'se':se},'scores':{}}
for m in ('F1','F2','F3','F4','F5'):
    c=F['forecasts'][m]['d9']; lo,hi,med=c['block_rate_lo95'],c['block_rate_hi95'],c['block_rate_median']
    hit=lo<=rate<=hi; vac=(hi-lo)/2>10*se
    out['scores'][m]={'median':med,'lo95':lo,'hi95':hi,'signed_log_error':math.log(med/rate),'rel_error':med/rate-1,
      'label':('HIT-VACUOUS' if vac else 'HIT') if hit else 'MISS','vacuous':vac,
      'within_25pct':abs(med/rate-1)<=0.25}
out['prediction_F1_F2_within_25pct_at_d9']='MET' if all(out['scores'][m]['within_25pct'] for m in ('F1','F2')) else 'NOT MET'
out['F4_falsified_at_d9']=out['scores']['F4']['label']!='HIT'
json.dump(out,open(f'{R}/final_check/score_c_d9.json','w'),indent=1); print(json.dumps(out,indent=1))
