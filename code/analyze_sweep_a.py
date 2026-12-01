# Analyzer for L addendum (a) (sliding-window sweep). Written and hashed BEFORE any sweep data exist.
# usage: analyze_sweep_a.py SWEEPDIR OUT.json     (reads SWEEPDIR/windows.jsonl and SWEEPDIR/ref_d*_j*_g*.json)
# Per (d,window,g,recipe in R1,R2): signed median ln(pred/ref), median interval width, hits and Clopper-Pearson coverage.
# Regressors from pooled replicate means: slope b and curvature c from WLS ln P = a + b(x-xc) + c(x-xc)^2 (x=ln p, xc = window log-centre),
# delta = h - b (h=(d+1)/2), kappa = c, I = 1[pmax>px], E = ln(p_centre/p_target) (e-folds from the window log-centre; analyst's reading of
# "extrapolation distance", fixed here before data). Models: M0 bias=a0+a1*delta*E+a2*kappa*E^2 ; M1 = M0 + a3*I*E ; OLS per d and recipe.
# Leave-one-window-out (all 3 g-cells of a window held out). Verdict per recipe: SUPPORTED iff M1 LOWO RMSE <= 0.75*M0 LOWO RMSE for BOTH
# d and a3 (all-window fit) has the same sign for both d; else NOT SUPPORTED. No p-values.
import sys, os, json, math, numpy as np
from scipy.stats import beta
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sweep_a import window, targets, PX, RS, GS, DS, SPAN
def wls(X, y, w):
    A = X.T @ (X * w[:, None]); C = np.linalg.inv(A); b = C @ (X.T @ (w * y)); return b, C
def fit(k, n, ps, d, tp):
    x = np.log(ps); P = k / n; y = np.log(P); w = k / (1 - P); xs = math.log(tp); h = (d + 1) / 2; out = {}
    X = np.c_[np.ones(5), x]; b, C = wls(X, y, w); g = np.array([1, xs]); out['R1'] = (g @ b, g @ C @ g)
    X = np.ones((5, 1)); b, C = wls(X, y - h * x, w); out['R2'] = (b[0] + h * xs, C[0, 0]); return out
def cp(k, n): return (beta.ppf(.025, k, n - k + 1) if k > 0 else 0.0, beta.ppf(.975, k + 1, n - k) if k < n else 1.0)
def main(sd, outf):
    reps = {}
    for l in open(os.path.join(sd, 'windows.jsonl')):
        r = json.loads(l); reps.setdefault((r['d'], r['j'], r['rep']), [None] * 5)[r['ip']] = (r['k'], r['n'])
    cells = []
    for d in DS:
        for j in range(7):
            ps = np.array(window(j)); R = [v for (dd, jj, rr), v in sorted(reps.items()) if dd == d and jj == j and all(x is not None for x in v)]
            if not R: continue
            K = np.array([[v[i][0] for i in range(5)] for v in R], float); N = np.array([[v[i][1] for i in range(5)] for v in R], float)
            Kp, Np = K.sum(0), N.sum(0); P = Kp / Np; x = np.log(ps); xc = x.mean(); z = x - xc
            b3, _ = wls(np.c_[np.ones(5), z, z * z], np.log(P), Kp / (1 - P)); slope, curv = float(b3[1]), float(b3[2]); h = (d + 1) / 2
            for gi, g in enumerate(GS):
                tp = targets(j)[gi]; f = f'{sd}/ref_d{d}_j{j}_g{g}.json'
                if not os.path.exists(f): continue
                ref = json.load(open(f))['truth']; E = xc - math.log(tp); I = int(RS[j] * PX > PX)
                for rc in ('R1', 'R2'):
                    bias = []; wid = []; hit = 0
                    for k, n in zip(K, N):
                        mu, var = fit(k, n, ps, d, tp)[rc]; bias.append(mu - math.log(ref)); wid.append(2 * 1.96 * math.sqrt(var)); hit += abs(mu - math.log(ref)) <= 1.96 * math.sqrt(var)
                    lo, hi = cp(hit, len(R))
                    cells.append(dict(d=d, j=j, r=RS[j], g=g, recipe=rc, nrep=len(R), bias_med=float(np.median(bias)), width_med=float(np.median(wid)), hits=int(hit), cov=hit / len(R), cp_lo=lo, cp_hi=hi,
                                      delta=h - slope, kappa=curv, I=I, E=E, ref=ref))
    res = dict(cells=cells, models={}, verdict={})
    for rc in ('R1', 'R2'):
        for d in DS:
            C = [c for c in cells if c['d'] == d and c['recipe'] == rc]
            if len({c['j'] for c in C}) < 7: res['models'][f'{rc}_d{d}'] = 'incomplete'; continue
            y = np.array([c['bias_med'] for c in C]); M0 = np.c_[np.ones(len(C)), [c['delta'] * c['E'] for c in C], [c['kappa'] * c['E'] ** 2 for c in C]]
            M1 = np.c_[M0, [c['I'] * c['E'] for c in C]]; js = np.array([c['j'] for c in C]); out = {}
            for nm, X in (('M0', M0), ('M1', M1)):
                se = []
                for j in range(7):
                    tr = js != j; b = np.linalg.lstsq(X[tr], y[tr], rcond=None)[0]; se += list((X[~tr] @ b - y[~tr]) ** 2)
                out[nm + '_lowo_rmse'] = float(np.sqrt(np.mean(se)))
            a = np.linalg.lstsq(M1, y, rcond=None)[0]; out['a3_all'] = float(a[3]); out['ratio'] = out['M1_lowo_rmse'] / out['M0_lowo_rmse']; res['models'][f'{rc}_d{d}'] = out
        ms = [res['models'].get(f'{rc}_d{d}') for d in DS]
        if all(isinstance(m, dict) for m in ms):
            ok = all(m['ratio'] <= 0.75 for m in ms) and np.sign(ms[0]['a3_all']) == np.sign(ms[1]['a3_all'])
            res['verdict'][rc] = 'SUPPORTED' if ok else 'NOT SUPPORTED'
        else: res['verdict'][rc] = 'incomplete'
    json.dump(res, open(outf, 'w'), indent=1); print(json.dumps(res['verdict']), json.dumps(res['models']))
if __name__ == '__main__': main(sys.argv[1], sys.argv[2])
