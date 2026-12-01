# BLIND-D / FINAL-CHECK (c) scoring at d=11 or d=13 (same rules as score_c_d9.py; LAUNCH AMENDMENT 3). Stdlib only.
# usage: python3 score_c_d.py D FORECASTS_JSON RESULT_JSON OUT_JSON ; need >= 400 errors at d=11, >= 100 at d=13 (registered).
import json,hashlib,math,sys
D=int(sys.argv[1]); fp,rp,op=sys.argv[2:5]; NEED={11:400,13:100}[D]
F=json.load(open(fp)); R=json.load(open(rp)); k,n=R['errors'],R['shots']
assert R['d']==D and abs(R['p']-1e-3)<1e-12, 'MISMATCH design'; assert k>=NEED, f'MISMATCH want >= {NEED} errors got {k}'
rate=k/n; se=math.sqrt(k)/n
out={'d':D,'inputs':{'forecasts':hashlib.sha256(open(fp,'rb').read()).hexdigest(),'direct':hashlib.sha256(open(rp,'rb').read()).hexdigest()},
     'direct':{'errors':k,'shots':n,'rate':rate,'se':se},'scores':{}}
for m,c in F['forecasts'].items():
    c=c.get(f'd{D}')
    if not c: continue
    lo,hi,med=c['block_rate_lo95'],c['block_rate_hi95'],c['block_rate_median']; hit=lo<=rate<=hi; vac=(hi-lo)/2>10*se
    out['scores'][m]={'median':med,'lo95':lo,'hi95':hi,'signed_log_error':math.log(med/rate),'rel_error':med/rate-1,'label':('HIT-VACUOUS' if vac else 'HIT') if hit else 'MISS'}
if D==11: out['prediction_F1_interval_misses_at_d11']='MET' if out['scores']['F1']['label']=='MISS' else 'NOT MET'
json.dump(out,open(op,'w'),indent=1); print(json.dumps(out['scores'],indent=1))
