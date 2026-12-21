"""Write <outdir>/_ctrl.h5 (non-targeting cells) and <outdir>/<gene>.h5
(cells of each gene): normalised (Replogle) + raw (scPerturb), float32.
usage: python -I song_extract.py <outdir> GENE1,GENE2,..."""
import sys, os, h5py, numpy as np
out, genes = sys.argv[1], sys.argv[2].split(',')
os.makedirs(out, exist_ok=True)
E = os.environ.get('EXT', 'ext') + '/'
a = h5py.File(E + 'replogle_fig/K562_essential_normalized_singlecell_01.h5ad', 'r')
b = h5py.File(E + 'scperturb/ReplogleWeissman2022_K562_essential.h5ad', 'r')
dec = lambda g, k: a[f'{g}/__categories/{k}'][:].astype(str)[a[f'{g}/{k}'][:]]
lab = dec('obs', 'gene'); cells = a['obs/cell_barcode'][:].astype(str)
ga = dec('var', 'gene_name')
def ids(f, k):
    d = f['var'][k]
    if isinstance(d, h5py.Group):
        return d['categories'][:].astype(str)[d['codes'][:]]
    if f'var/__categories/{k}' in f:
        return f[f'var/__categories/{k}'][:].astype(str)[d[:]]
    return d[:].astype(str)
ia, ib = ids(a, 'gene_id'), ids(b, 'ensembl_id')
pos = {g: i for i, g in enumerate(ib)}
col = np.array([pos[g] for g in ia])
ctrl = np.where(lab == 'non-targeting')[0]
print('controls', len(ctrl))
def rows(ds, r):
    return np.vstack([ds[r[i:i + 2000], :] for i in range(0, len(r), 2000)])
Cn = rows(a['X'], ctrl); Cr = rows(b['X'], ctrl)[:, col]
def write(path, r, N, R):
    with h5py.File(path, 'w') as h:
        h['norm'] = N.astype(np.float32)
        h['raw'] = R.astype(np.float32)
        h['cells'] = cells[r].astype('S')
        h['label'] = lab[r].astype('S')
        h['genes'] = ga.astype('S')
if not os.path.exists(f'{out}/_ctrl.h5'):
    write(f'{out}/_ctrl.h5', ctrl, Cn, Cr)
for g in genes:
    p = np.where(lab == g)[0]
    if len(p) == 0:
        print('missing', g); continue
    write(f'{out}/{g}.h5', p, rows(a['X'], p), rows(b['X'], p)[:, col])
    print(g, len(p))
