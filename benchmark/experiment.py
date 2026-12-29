"""Reproducible masking experiment. No network unless --fetch is requested."""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
from time import process_time_ns
from urllib.parse import quote
from urllib.request import urlopen

for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np
import scipy
from scipy import linalg, ndimage as ndi, stats
from scipy.interpolate import RBFInterpolator
import tifffile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
import papyrus_gap as pg

BUCKET = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'
SAMPLES = json.loads((ROOT/'benchmark/samples.json').read_text())
FULL = pg.SQUARE


def read_item(item, cache, fetch=False):
    files = {}
    for name, digest in item['sha256'].items():
        key = item['base'] + name
        path = (cache/key).resolve()
        if not path.is_relative_to(cache.resolve()) or not key.startswith('PHerc'):
            raise ValueError('Invalid key')
        if not path.is_file() and fetch:
            with urlopen(BUCKET+quote(key), timeout=90) as r:
                data = r.read(30_000_001)
            if len(data) > 30_000_000 or hashlib.sha256(data).hexdigest() != digest:
                raise ValueError('File too large or SHA-256 mismatch on ' + key)
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open('xb') as f:
                f.write(data)
        if not path.is_file():
            raise FileNotFoundError(f'{key} missing. Review the data terms and use --fetch.')
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError('SHA-256 mismatch on ' + key)
        files[name] = path
    return np.stack([tifffile.imread(files[c+'.tif']) for c in 'xyz'], axis=-1)


def footprints(x):
    valid = pg.present(x)
    ids, _ = ndi.label(ndi.binary_fill_holes(valid) & ~valid, FULL)
    objects = [ids[o] == i+1 for i, o in enumerate(ndi.find_objects(ids))]
    return [next(m for m in objects if m.sum() == size) for size in [15, 38, 60, 103]]


def draw(x, scroll, masks, n, seed=241229):
    valid = pg.present(x)
    free = valid.copy()
    rng = np.random.default_rng(seed+int(scroll[5:]))
    points = np.argwhere(ndi.binary_erosion(valid, FULL, iterations=6))
    spots = points[rng.permutation(len(points))]
    pos = 0
    for j in range(n):
        for mask in masks:
            turns = int(rng.integers(4))
            m = np.rot90(mask, turns)
            a, b = m.shape
            while pos < len(spots):
                u, v = spots[pos]
                pos += 1
                r, c = int(u)-a//2, int(v)-b//2
                y0, y1, x0, x1 = r-11, r+a+11, c-11, c+b+11
                if y0 < 0 or x0 < 0 or y1 > x.shape[0] or x1 > x.shape[1]:
                    continue
                hidden = np.zeros((a+22, b+22), dtype=bool)
                hidden[11:-11, 11:-11] = m
                crop = x[y0:y1, x0:x1].astype(float)
                halo = ndi.binary_dilation(hidden, FULL, iterations=3)
                if not np.all(free[y0:y1, x0:x1][halo]):
                    continue
                free[y0:y1, x0:x1][hidden] = False
                obs = crop.copy()
                obs[hidden] = -1
                location = dict(scroll=scroll, trial=j, area=int(hidden.sum()), row=r, col=c, turns=turns)
                yield location, crop, obs, hidden
                break
            else:
                raise ValueError('Insufficient intact support')


def normal(x, mask):
    i, j = np.where(mask)
    n = np.cross(x[i+1,j]-x[i-1,j], x[i,j+1]-x[i,j-1])
    return n/np.maximum(np.linalg.norm(n, axis=-1, keepdims=True), 1.e-8)


def finite_difference(y, m, which):
    # Place one coefficient per hidden vertex in a vector-valued linear system.
    offsets = np.array([(r,c) for r in (-1,0,1) for c in (-1,0,1)])
    d = np.array([[0,1,0, 0,-2,0, 0,1,0], [0,0,0, 1,-2,1, 0,0,0],
                  [1,0,-1, 0,0,0, -1,0,1]], float)
    d[2] *= np.sqrt(2.)/4
    if which != 'bending':
        d = d[:2].sum(axis=0, keepdims=True)
    ctrs = np.argwhere(m if which == 'harmonic' else ndi.binary_dilation(m,FULL))
    ref = y[ndi.binary_dilation(m,FULL,iterations=2)&~m].mean(axis=0)
    rc = ctrs[:,None,:]+offsets[None,:,:]
    indices = np.full(m.shape,-1,int)
    indices[m] = np.arange(m.sum())
    lookup = tuple(rc.transpose(2,0,1))
    p = indices[lookup]
    i, j = np.where(p >= 0)
    a = np.zeros((len(ctrs),len(d),int(m.sum())))
    a[i,:,p[i,j]] = d[:,j].T
    b = y[lookup]-ref
    b[p >= 0] = 0
    a = a.reshape(-1, int(m.sum()))
    b = (d @ b).reshape(-1,3)
    if which == 'harmonic':
        return ref + linalg.solve(a, -b, assume_a='sym')
    return ref + linalg.solve(a.T@a, -a.T@b, assume_a='pos')


def radial(y, m, radius, method):
    context = ndi.binary_dilation(m,FULL,iterations=radius) & pg.present(y) & ~m
    offset = y[context].mean(axis=0)
    model = RBFInterpolator(np.argwhere(context), y[context]-offset, kernel=method,
                            degree=2 if method == 'quintic' else 1, smoothing=0)
    return offset + model(np.argwhere(m))


def point_methods(y,m):
    for name in ('harmonic', 'bilaplace', 'bending'):
        yield name, lambda: finite_difference(y,m,name)
    for radius, family in ((2,'thin_plate_spline'), (4,'thin_plate_spline'), (4,'cubic'), (4,'quintic')):
        yield f'{family}_{radius}', lambda: radial(y,m,radius,family)
    yield 'matern_iso', lambda: pg.predict(y,m,directional=False)[0]
    yield 'gap', lambda: pg.predict(y,m)


def one(ix, truth, obs, m, errors):
    methods = {}
    n = normal(truth, m)
    for name, fit in point_methods(obs,m):
        start = process_time_ns()
        q = fit()
        if name == 'gap':
            q,u,_ = q
            diagnostics = pg.diagnostics(obs,m,q,u)
            flags = pg.review_flags(diagnostics)
        ms = (process_time_ns()-start)/1e6
        delta = q - truth[m]
        d = np.linalg.norm(delta,axis=1)
        if not np.isfinite(d).all():
            raise ValueError('Invalid estimate')
        methods[name] = dict(mean=float(d.mean()),peak=float(d.max()),
                             normal=float(abs((delta*n).sum(axis=1)).mean()),ms=ms)
        errors.setdefault(name,[]).append(d)
    return dict(**ix, diagnostics=diagnostics, flags=flags, methods=methods)


def summarize(rows, errors, indices):
    out = {}
    for name in errors:
        m = [rows[i]['methods'][name] for i in indices]
        a = np.array([q['mean'] for q in m])
        pts = np.concatenate([errors[name][i] for i in indices])
        out[name] = dict(mean=a.mean(), median=np.median(a), normal=np.mean([q['normal'] for q in m]),
                         p95_point=np.percentile(pts,95), max_point=pts.max(),
                         median_ms=np.median([q['ms'] for q in m]))
    return dict(holes=len(indices), points=sum(rows[i]['area'] for i in indices), methods=out)


def run(cache, fetch, out):
    design = json.loads((ROOT/'benchmark/design.json').read_text())
    for f, digest in design['file_sha256'].items():
        if hashlib.sha256((ROOT/f).read_bytes()).hexdigest() != digest:
            raise ValueError(f'The frozen method or dataset manifest changed: {f}')
    out.mkdir(parents=True, exist_ok=True)
    masks = footprints(read_item(SAMPLES[1],cache,fetch))
    rows, errors, summary = [], {}, {}
    for item in SAMPLES:
        scroll = item['base'][:9]
        x = read_item(item,cache,fetch)
        reserved = scroll in design['reserved']
        for ix,truth,obs,m in draw(x,scroll,masks,16 if reserved else 18):
            rows.append(one(ix,truth,obs,m,errors))
        print('Complete',scroll,len(rows),flush=True)
    for group, scrolls in [('dev',design['development']),('test',design['reserved'])]+[
            (s,[s]) for s in design['development']+design['reserved']]:
        ids = [i for i,q in enumerate(rows) if q['scroll'] in scrolls]
        take = [i for i in ids if not rows[i]['flags']]
        skip = [i for i in ids if rows[i]['flags']]
        rho = stats.spearmanr([rows[i]['diagnostics']['rms'] for i in ids],
                              [rows[i]['methods']['gap']['mean'] for i in ids]).statistic
        summary[group] = dict(all=summarize(rows,errors,ids),
                              review=summarize(rows,errors,take) if take else None,
                              skipped=summarize(rows,errors,skip) if skip else None,
                              uncertainty_rank=float(rho))
    output = dict(versions=dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__,
                                tifffile=tifffile.__version__), summary=summary)
    for f,d in [('summary.json',output),('trials.json',rows)]:
        (out/f).write_text(json.dumps(d, indent=2, allow_nan=False)+'\n')
    for group in ('dev','test'):
        part = summary[group]
        print(group,'rank',round(part['uncertainty_rank'],3))
        for key in ('all','review','skipped'):
            subset = part[key]
            if subset:
                print(key,subset['holes'],[(k,round(v['mean'],4)) for k,v in subset['methods'].items()])


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=Path,default=ROOT/'cache/data')
    p.add_argument('--fetch',action='store_true',help='Download the five public meshes under the linked data terms')
    p.add_argument('--out',type=Path,default=ROOT/'run')
    args = p.parse_args()
    run(args.cache,args.fetch,args.out)
