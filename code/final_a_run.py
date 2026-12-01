# FINAL-CHECK item (a): second window (1.5,2,2.5,3,4)e-3, d=3,5,7, 300 replicates, each point simulated until >= 3000 logical errors
# (instead of 300). Same circuit/decoder/chunk sizes as fitdata_bw.py (chunks_bw.json); seed SeedSequence([21,rep,d,ip]). Resumable manifest.
# usage (cwd = this dir, PYTHONPATH=<pylib> OMP_NUM_THREADS=1): python3 final_a_run.py OUTDIR NPROC
import sys, os, json, time, numpy as np, pymatching
from multiprocessing import Pool
from truth import circuit
PS = [1.5e-3, 2e-3, 2.5e-3, 3e-3, 4e-3]; NERR = 3000
CH = json.load(open('../results/chunks_bw.json')); _cache = {}
def get(d, ip):
    if (d, ip) not in _cache:
        c = circuit(d, PS[ip], 'full'); _cache[(d, ip)] = (c, pymatching.Matching.from_detector_error_model(c.detector_error_model(decompose_errors=True)))
    return _cache[(d, ip)]
def one(a):
    rep, d, ip = a; c, m = get(d, ip); chunk = CH[f'{d},{ip}']; t = time.time()
    seed = int(np.random.SeedSequence([21, rep, d, ip]).generate_state(1, dtype=np.uint64)[0] % (2**63))
    s = c.compile_detector_sampler(seed=seed); k = n = 0
    while k < NERR:
        x, o = s.sample(chunk, separate_observables=True); k += int((m.decode_batch(x)[:, 0] != o[:, 0]).sum()); n += chunk
    return dict(key=f'{rep},{d},{ip}', res=dict(rep=rep, d=d, ip=ip, k=k, n=n), secs=round(time.time() - t, 1))
if __name__ == "__main__":
    out, nproc = sys.argv[1], int(sys.argv[2]); os.makedirs(out, exist_ok=True)
    mf = f'{out}/manifest_a.jsonl'; done = set()
    if os.path.exists(mf):
        for l in open(mf):
            try: done.add(json.loads(l)['key'])
            except Exception: pass
    T = [(r, d, ip) for d in (3, 5, 7) for ip in range(5) for r in range(300)]
    T.sort(key=lambda a: (a[0], -a[1], a[2]))   # replicate index outermost: balanced partial progress; costly d first within a replicate
    T = [a for a in T if f'{a[0]},{a[1]},{a[2]}' not in done]
    print(time.ctime(), 'todo', len(T), flush=True)
    with Pool(nproc) as P, open(mf, 'a') as f:
        for i, x in enumerate(P.imap_unordered(one, T, chunksize=1)):
            f.write(json.dumps(x) + '\n'); f.flush()
            if i % 50 == 0: print(time.ctime(), 'done', i, '/', len(T), flush=True)
    rows = [json.loads(l)['res'] for l in open(mf)]
    json.dump(sorted(rows, key=lambda x: (x['rep'], x['d'], x['ip'])), open(f'{out}/fit_a.json', 'w')); print(time.ctime(), 'ALLDONE', len(rows), flush=True)
