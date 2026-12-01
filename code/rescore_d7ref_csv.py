# Read-out of results/L_d7ref_rescore.json (written by rescore_d7ref.py) into a per-cell CSV. No computation beyond reformatting.
import json, csv
R = '../results'
d = json.load(open(f'{R}/L_d7ref_rescore.json')); fro = d['_frozen']; ref = d['_refined']
KEY = {1e-3: '1e-3', 1e-4: '1e-4', 1e-5: '1e-5', 1e-6: '1e-6'}
rows = []
for k, v in sorted(d.items()):
    if k.startswith('_'): continue
    p = k.split('|'); tp = float(p[3]); fz = [x for x in fro if float(x) == tp][0]; rk = KEY[tp]
    rows.append(dict(window={'w1': 'first', 'w2': 'second', 'fa': 'second_3000err'}[p[0]], recipe=p[1], d=7, target_p=tp,
        ref_frozen=fro[fz]['est'], se_frozen=fro[fz]['se'], ref_refined=ref[rk]['est'], se_refined=ref[rk]['se'],
        hits_frozen=int(v['old']['k']), range_min_frozen=v['old']['kmin'], range_max_frozen=v['old']['kmax'], class_frozen=v['old']['label'],
        hits_refined=int(v['new']['k']), range_min_refined=v['new']['kmin'], range_max_refined=v['new']['kmax'], class_refined=v['new']['label']))
with open(f'{R}/L_d7ref_rescore_cells.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(len(rows), 'rows')
