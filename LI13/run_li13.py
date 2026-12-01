"""L-I1.3 runner (see LI13/PLAN.md). Usage: python run_li13.py OUTDIR   (needs numpy, scipy)"""
import os, sys, json, csv, math
HERE = os.path.dirname(os.path.abspath(__file__)); L = os.path.abspath(os.path.join(HERE, '..'))
sys.path.insert(0, L + '/code')
import numpy as np
from scipy.stats import norm, spearmanr
from scipy.optimize import brentq
import coverage as CM, coverage_bw as CB, analyze_main as AM
AM.R = L + '/results'
CSTAR = brentq(lambda c: norm.cdf(1.96 - c) - norm.cdf(-1.96 - c) - 0.90, 0, 3)


def law(b, s): return float(norm.cdf(1.96 - b / s) - norm.cdf(-1.96 - b / s))


def cells(mod, reps, truth, ds=(3, 5, 7), targets=None):
    targets = targets or mod.TARGETS; acc = {}
    for data in reps:
        for tp in targets:
            o = mod.fit_all({d: data[d] for d in ds}, tp)
            for (rc, d), (mu, var) in o.items():
                t = truth.get((d, tp))
                if t is None: continue
                acc.setdefault((rc, d, tp), []).append((mu, var, math.log(t)))
    rows = []
    for key in sorted(acc):
        a = np.array(acc[key]); mu, var, lt = a[:, 0], a[:, 1], a[0, 2]
        hits = int((np.abs(lt - mu) <= 1.96 * np.sqrt(var)).sum()); R = len(mu)
        b = float(mu.mean() - lt); s = float(math.sqrt(var.mean())); se = float(mu.std(ddof=1))
        meas = hits / R; pred = law(b, s); pred_e = law(b, se)
        ratio = abs(b) / s
        if ratio < 0.01: ncrit = 'never'
        elif ratio >= CSTAR: ncrit = 'already_below_at_300'
        else: ncrit = 300.0 * (CSTAR * s / abs(b)) ** 2
        rows.append(dict(recipe=key[0], d=key[1], target=key[2], reps=R, hits=hits, meas=meas, b=b, s=s, s_emp=se, s_emp_over_s=se / s,
                         b_over_s=b / s, pred=pred, pred_semp=pred_e, err=pred - meas, err_semp=pred_e - meas, n_crit=ncrit))
    return rows


def verdict(rows, label):
    err = np.array([r['err'] for r in rows]); meas = np.array([r['meas'] for r in rows]); pred = np.array([r['pred'] for r in rows])
    rm = lambda e: float(math.sqrt(np.mean(np.square(e))))
    base95 = rm(0.95 - meas); basemed = rm(np.median(meas) - meas)
    out = dict(label=label, n=len(rows), frac_within_0p05=float((np.abs(err) <= 0.05).mean()), max_abs=float(np.abs(err).max()), rmse_law=rm(err),
               rmse_const95=base95, rmse_constmed=basemed, spearman=float(spearmanr(pred, meas)[0]),
               rmse_law_semp=rm([r['err_semp'] for r in rows]), frac_within_0p05_semp=float((np.abs([r['err_semp'] for r in rows]) <= 0.05).mean()),
               unexplained_low_cov=[(r['recipe'], r['d'], r['target']) for r in rows if r['meas'] < 0.90 and abs(r['b_over_s']) < 0.3],
               median_semp_over_s=float(np.median([r['s_emp_over_s'] for r in rows])))
    out['BL1'] = out['frac_within_0p05'] >= 0.90; out['BL2'] = out['max_abs'] <= 0.10
    out['BL3'] = out['rmse_law'] <= 0.5 * base95 and out['rmse_law'] <= basemed; out['BL4'] = out['spearman'] >= 0.9
    out['SUPPORTED'] = all(out[k] for k in ('BL1', 'BL2', 'BL3', 'BL4'))
    return out


def main(outdir):
    os.makedirs(outdir, exist_ok=True)
    T = AM.load_truth(); truth = {(d, p): x['truth'] for (d, p), x in T.items()}
    res = {}
    for name, mod, fit, stored in (('main', CM, 'fit_d357.json', 'L_coverage.csv'), ('bw', CB, 'fit_bw.json', 'L_bw_coverage.csv')):
        reps = mod.load_reps(f'{L}/results/{fit}'); rows = cells(mod, reps, truth)
        st = {(r['recipe'], int(r['d']), float(r['target'])): int(r['hits']) for r in csv.DictReader(open(f'{L}/results/{stored}'))}
        mism = [(k, st.get(k), r['hits']) for r in rows for k in [(r['recipe'], r['d'], r['target'])] if st.get(k) != r['hits']]
        assert not mism and len(rows) == len(st), f'G0 MISMATCH {name}: {mism[:5]} rows {len(rows)} vs {len(st)}'
        print(name, 'G0 ok', len(rows), 'cells', flush=True)
        res[name] = dict(verdict=verdict(rows, name), cells=rows)
    res['cstar'] = CSTAR
    json.dump(res, open(os.path.join(outdir, 'li13_results.json'), 'w'), indent=1, default=str)
    for k in ('main', 'bw'): print(json.dumps(res[k]['verdict'], default=str))
    for k in ('main', 'bw'):
        with open(os.path.join(outdir, f'li13_cells_{k}.csv'), 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(res[k]['cells'][0])); w.writeheader(); w.writerows(res[k]['cells'])


if __name__ == '__main__':
    main(sys.argv[1])
