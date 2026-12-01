# L addendum (a): crossing vs local curvature, sliding-window sweep. Registered in PLAN.md (addendum (a)); runner for the sweep.
# modes:  chunks OUT NPROC            pilot chunk sizes per (d,window,point)
#         windows OUTDIR NPROC [NREP] replicate datasets, resumable jsonl manifest OUTDIR/windows.jsonl
#         refs OUTDIR NPROC           42 IS references (truth.Model, rel=0.02, tmax=1500), one json per cell
# Design constants (frozen in PLAN): d in {3,5}; px=7.74e-3; r=pmax/px in R; window = 5 log-spaced points, pmax/pmin=2.67;
# targets p_t = pmin*10^-g, g in {0.5,1,2}; >=300 failures per point; seed SeedSequence([15,rep,d,ip,j]) (j = window index).
import sys, os, json, time, math, numpy as np, stim, pymatching
from multiprocessing import Pool
from truth import circuit, Model
PX = 7.74e-3; RS = [0.2, 0.3, 0.45, 0.7, 1.0, 1.5, 2.0]; SPAN = 2.67; GS = [0.5, 1.0, 2.0]; DS = (3, 5)
def window(j):
    pmax = RS[j] * PX; pmin = pmax / SPAN
    return [pmin * SPAN ** (i / 4) for i in range(5)]
def targets(j): return [window(j)[0] * 10 ** (-g) for g in GS]
_c = {}
def get(d, j, ip):
    k = (d, j, ip)
    if k not in _c:
        c = circuit(d, window(j)[ip], 'full'); _c[k] = (c, pymatching.Matching.from_detector_error_model(c.detector_error_model(decompose_errors=True)))
    return _c[k]
def pilot(a):
    d, j, ip = a; c, m = get(d, j, ip); s = c.compile_detector_sampler(seed=999); k = n = 0; B = 200000 if d < 5 else 50000
    while (k < 20 and n < 4e8): 
        x, o = s.sample(B, separate_observables=True); k += int((m.decode_batch(x)[:, 0] != o[:, 0]).sum()); n += B
    return f'{d},{j},{ip}', max(100, int(20 / (max(1, k) / n))), k, n
def one(a):
    rep, d, j, ip, chunk = a; c, m = get(d, j, ip)
    seed = int(np.random.SeedSequence([15, rep, d, ip, j]).generate_state(1, dtype=np.uint64)[0] % (2 ** 63))
    s = c.compile_detector_sampler(seed=seed); k = n = 0
    while k < 300:
        x, o = s.sample(chunk, separate_observables=True); k += int((m.decode_batch(x)[:, 0] != o[:, 0]).sum()); n += chunk
    return dict(rep=rep, d=d, j=j, ip=ip, k=k, n=n)
def ref(a):
    d, j, g, out = a; pt = window(j)[0] * 10 ** (-g); f = f'{out}/ref_d{d}_j{j}_g{g}.json'
    if os.path.exists(f): return f
    seed = int(np.random.SeedSequence([15, 99, d, j, int(g * 10)]).generate_state(1)[0])
    m = Model(d, pt, seed); r = m.run(tag=f'd{d}j{j}g{g}', rel=0.02, tmax=1500, log=lambda *x: None); r.update(j=j, g=g, seed=seed)
    json.dump(r, open(f + '.tmp', 'w')); os.replace(f + '.tmp', f); return f
if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'chunks':
        out = sys.argv[2]; tasks = [(d, j, ip) for d in DS for j in range(7) for ip in range(5)]
        with Pool(int(sys.argv[3])) as P: res = P.map(pilot, tasks, chunksize=1)
        json.dump({k: dict(chunk=c, k=k2, n=n) for k, c, k2, n in res}, open(out, 'w')); print('chunks done', len(res))
    elif mode == 'windows':
        out = sys.argv[2]; nproc = int(sys.argv[3]); nrep = int(sys.argv[4]) if len(sys.argv) > 4 else 100
        ch = json.load(open(os.path.join(out, 'chunks.json'))); mf = os.path.join(out, 'windows.jsonl'); done = set()
        if os.path.exists(mf):
            for l in open(mf):
                try: r = json.loads(l); done.add((r['rep'], r['d'], r['j'], r['ip']))
                except Exception: pass
        # high-cost (d=5) first so the tail is d=3; order by rep so partial runs have complete replicates for early reps
        tasks = [(r, d, j, ip, ch[f'{d},{j},{ip}']['chunk']) for r in range(nrep) for d in DS for j in range(7) for ip in range(5) if (r, d, j, ip) not in done]
        print('todo', len(tasks), flush=True); t = time.time()
        with Pool(nproc) as P, open(mf, 'a') as fh:
            for i, r in enumerate(P.imap_unordered(one, tasks, chunksize=1)):
                fh.write(json.dumps(r) + '\n'); fh.flush()
                if i % 200 == 0: print(i, round(time.time() - t), flush=True)
        print('DONE', round(time.time() - t))
    elif mode == 'refs':
        out = sys.argv[2]; tasks = [(d, j, g, out) for d in DS for j in range(7) for g in GS]
        with Pool(int(sys.argv[3])) as P:
            for f in P.imap_unordered(ref, tasks, chunksize=1): print('done', f, flush=True)
        print('REFS DONE')
