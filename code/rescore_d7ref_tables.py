# Writes the LaTeX bodies of SM Table S20 (recipe-level counts and the class transition matrix) from results/L_d7ref_rescore_cells.csv,
# the single source for both. Run from code/. Outputs ../paper/tab_resc_rows.tex and ../paper/tab_resc_matrix.tex.
import csv, collections
R = '../results'
rows = list(csv.DictReader(open(f'{R}/L_d7ref_rescore_cells.csv')))
def cnt(sel):
    a = [0] * 8
    for r in sel:
        a[0] += int(r['hits_frozen']) < 270; a[1] += r['class_frozen'] == 'below'; a[2] += r['class_frozen'] == 'undec'; a[3] += r['class_frozen'] == 'above'
        a[4] += int(r['hits_refined']) < 270; a[5] += r['class_refined'] == 'below'; a[6] += r['class_refined'] == 'undec'; a[7] += r['class_refined'] == 'above'
    return a
def line(name, rc, a): return f"{name} & {rc} & {a[0]}$\\to${a[4]} & {a[1]}$\\to${a[5]} & {a[2]}$\\to${a[6]} & {a[3]}$\\to${a[7]}\\\\"
out = []
nm = {'first': 'first window', 'second': 'second window'}
for w in ('first', 'second'):
    for rc, lab in (('R1', 'R1'), ('R2', 'R2'), ('R3', 'R3'), ('R4p', "R4$'$"), ('R5', 'R5')):
        out.append(line(nm[w], lab, cnt([r for r in rows if r['window'] == w and r['recipe'] == rc])))
for rc in ('R1', 'R2', 'R3'):
    out.append(line('2nd window, 3000 errors, four targets', rc, cnt([r for r in rows if r['window'] == 'second_3000err' and r['recipe'] == rc])))
out.append(line('2nd window, 3000 errors, registered cells ($p=10^{-5},10^{-6}$)', 'R1',
                cnt([r for r in rows if r['window'] == 'second_3000err' and r['recipe'] == 'R1' and float(r['target_p']) in (1e-5, 1e-6)])))
open('../paper/tab_resc_rows.tex', 'w').write('\n'.join(out)[:-2] + '%\n')  # last row's line break is written in supplement.tex
sel = [r for r in rows if r['window'] in ('first', 'second') and r['recipe'] in ('R1', 'R2', 'R3', 'R4p', 'R5')]
M = collections.Counter((r['class_frozen'], r['class_refined']) for r in sel)
C = ['below', 'undec', 'above']; nm2 = {'below': 'below', 'undec': 'undecided', 'above': 'above'}
mat = [f"{nm2[a]} & " + ' & '.join(str(M[(a, b)]) for b in C) + f" & {sum(M[(a,b)] for b in C)}\\\\" for a in C]
open('../paper/tab_resc_matrix.tex', 'w').write('\n'.join(mat)[:-2] + '%\n')
print(len(sel), 'cells; undecided decided', M[('undec', 'below')] + M[('undec', 'above')], 'of', sum(M[('undec', b)] for b in C),
      '; decided->undecided', M[('below', 'undec')] + M[('above', 'undec')], '; reversals', M[('below', 'above')] + M[('above', 'below')])
print('\n'.join(out)); print('\n'.join(mat))
# R4' cell-level changes, for the caption
for r in sel:
    if r['recipe'] == 'R4p' and r['class_frozen'] != r['class_refined']: print('changed', r['window'], r['recipe'], r['target_p'], r['class_frozen'], '->', r['class_refined'])
