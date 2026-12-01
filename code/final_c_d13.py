# BLIND-D holdout d=13 (also FINAL-CHECK (f) tier-2 target size, PAPER code path, NOT the separate implementation): direct Monte Carlo at d=13, p=1e-3, rounds=d.
# FIXED DESIGN (unbiased k/n): DESIGN_SHOTS total in CHUNK-shot chunks; seeds SeedSequence([41,13,k]); one json per chunk.
# Extension rule (fixed now, LAUNCH AMENDMENT 3): if pooled errors < 100 after the design, run further blocks of 1000 chunks until >= 100.
# usage (cwd = this dir, PYTHONPATH=<pylib> OMP_NUM_THREADS=1): python3 final_c_d13.py OUTDIR NPROC
import sys, os, json, time, numpy as np, stim, pymatching
from multiprocessing import Pool
from truth import circuit
D = 13; P = 1e-3; CHUNK = 2_000_000; SUB = 50_000; DESIGN = 8500; BLOCK = 1000; NEED = 100
_c = {}
def one(a):
    k, out = a; f = f"{out}/c{k}.json"
    if os.path.exists(f): return f
    if 'm' not in _c:
        c = circuit(D, P, 'full'); _c['c'] = c; _c['m'] = pymatching.Matching.from_detector_error_model(c.detector_error_model(decompose_errors=True))
    seed = int(np.random.SeedSequence([41, D, k]).generate_state(1, dtype=np.uint64)[0] % (2**63))
    s = _c['c'].compile_detector_sampler(seed=seed); e = n = 0; t = time.time()
    while n < CHUNK:
        x, o = s.sample(SUB, separate_observables=True); e += int((_c['m'].decode_batch(x)[:, 0] != o[:, 0]).sum()); n += SUB
    json.dump(dict(k=k, e=e, n=n, seed=seed, secs=time.time() - t), open(f + ".tmp", "w")); os.replace(f + ".tmp", f); return f
def tally(out):
    E = N = 0
    for f in os.listdir(out):
        if f.startswith("c") and f.endswith(".json"):
            r = json.load(open(f"{out}/{f}")); E += r["e"]; N += r["n"]
    return E, N
if __name__ == "__main__":
    out, nproc = sys.argv[1], int(sys.argv[2]); os.makedirs(out, exist_ok=True)
    nxt = 0; hi = DESIGN
    with Pool(nproc) as pool:
        while True:
            todo = [(k, out) for k in range(nxt, hi) if not os.path.exists(f"{out}/c{k}.json")]
            print(time.ctime(), "chunks", nxt, "to", hi, "todo", len(todo), flush=True); n = 0
            for f in pool.imap_unordered(one, todo, chunksize=1):
                n += 1
                if n % 24 == 0: E, N = tally(out); print(time.ctime(), "errors", E, "shots", N, flush=True)
            E, N = tally(out); print(time.ctime(), "block done: errors", E, "shots", N, "rate", E / N if N else 0, flush=True)
            if E >= NEED: break
            nxt, hi = hi, hi + BLOCK
    E, N = tally(out); json.dump(dict(d=D, p=P, errors=E, shots=N, rate=E / N, chunks=len([f for f in os.listdir(out) if f.startswith('c') and f.endswith('.json')])), open(f"{out}/RESULT.json", "w")); print(time.ctime(), "ALLDONE", E, N, E / N, flush=True)
