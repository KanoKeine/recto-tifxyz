"""CT profile audit of natural gaps. Does not modify or refit the frozen method."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
from experiment import ROOT, SAMPLES, read_item, pg, np, ndi, normal
from recto import inspect

VOL = {'PHerc0814':'20250804134230-9.362um-1.2m-113keV-masked.zarr/',
       'PHerc0172':'20261206143101-7.910um-53keV-vctomo-pag80-masked.zarr/'}
DEPTH = np.arange(-32.,33.)


def coordinates(cache):
    for sample in SAMPLES:
        name = sample['base'][:9]
        if name not in VOL:
            continue
        x = read_item(sample,cache)
        y, labels, regions, _ = inspect(x)
        for region in regions:
            if region['result'] != 'review_proposal':
                continue
            a,b,c,d = region['bbox_rc']
            ids,_ = ndi.label(~pg.present(x),pg.SQUARE)
            area = ids == region['id']
            ring = ndi.binary_dilation(area,pg.SQUARE) & ~area
            group = ring|area
            sites = y[group].astype(float)
            vectors = normal(y.astype(float),group)
            paths = sites[:,None,:] + DEPTH[None,:,None]*vectors[:,None,:]
            yield name, region, area[group], paths


def needed(paths):
    # All eight corners for trilinear interpolation, Z/Y/X chunk order.
    vox = np.floor(paths[...,::-1]).astype(np.int64).reshape(-1,3)
    return {tuple(map(int,k)) for dx in np.ndindex(2,2,2)
            for k in np.unique((vox+np.asarray(dx))//128,axis=0)}


def volume_keys(cache):
    result = set()
    for name, _, _, paths in coordinates(cache):
        base = name+'/volumes/'+VOL[name]
        result.update([base+'.zattrs',base+'0/.zarray'])
        result.update([base+'0/'+'/'.join(map(str,triplet)) for triplet in needed(paths)])
    return sorted(result)


def validate_data(cache, fetch):
    from urllib.request import urlopen
    from urllib.parse import quote
    from experiment import BUCKET
    sources = json.loads((ROOT/'benchmark/ct.json').read_text())
    if sorted(sources) != volume_keys(cache):
        raise ValueError('Reconstructed CT keys differ from the published manifest')
    for key,rec in sources.items():
        f = (cache/key).resolve()
        if not f.is_relative_to(cache.resolve()) or not key.startswith('PHerc'):
            raise ValueError('Invalid CT location')
        if not f.is_file() and fetch:
            if not 0 < rec['bytes'] < 2400000:
                raise ValueError('Unexpected file size')
            with urlopen(BUCKET+quote(key),timeout=90) as r:
                blob = r.read(rec['bytes']+1)
            if hashlib.sha256(blob).hexdigest() != rec['sha256']:
                raise ValueError('Unexpected content in ' + key)
            f.parent.mkdir(parents=True,exist_ok=True)
            with f.open('xb') as w:
                w.write(blob)
        if not f.is_file() or hashlib.sha256(f.read_bytes()).hexdigest() != rec['sha256']:
            raise ValueError('CT data missing or changed: '+key)


def sample(cache, name, paths):
    base = cache/name/'volumes'/VOL[name]
    axes = json.loads((base/'.zattrs').read_text())['multiscales'][0]
    meta = json.loads((base/'0/.zarray').read_text())
    transforms = axes['datasets'][0]['coordinateTransformations']
    if ([x['name'] for x in axes['axes']] != ['z','y','x'] or
        any(t['type'] not in ('scale','translation') or
            t.get('scale',[1]*3) != [1]*3 or t.get('translation',[0]*3) != [0]*3
            for t in transforms) or axes['datasets'][0]['path'] != '0'):
        raise ValueError('Unsupported axes or transform')
    if (meta['chunks'] != [128]*3 or meta['dtype'] != '|u1' or meta['order'] != 'C'
            or meta['filters'] or meta['dimension_separator'] != '/' or meta['zarr_format'] != 2):
        raise ValueError('Unknown storage layout')
    xyz = paths[...,::-1].reshape(-1,3)
    a = np.floor(xyz).astype(int)
    if not ((a >= 0).all() and (a+1 < meta['shape']).all()):
        raise ValueError('Path leaves the underlying scan')
    frac = xyz-a
    chunks = {}
    for triplet in needed(paths):
        blob = (base/'0'/('/'.join(map(str,triplet)))).read_bytes()
        if meta['compressor']:
            from numcodecs import get_codec
            blob = get_codec(meta['compressor']).decode(blob)
        chunks[triplet] = np.frombuffer(blob,np.uint8).reshape(128,128,128)
    result = np.zeros(len(a))
    for corner in np.ndindex(2,2,2):
        v = a+corner
        wt = np.where(corner,frac,1-frac).prod(axis=1)
        w = v//128
        for key, tile in chunks.items():
            pick = (w == key).all(axis=1)
            result[pick] += tile[tuple((v[pick]%128).T)] * wt[pick]
    return result.reshape(paths.shape[:2])


def cosine(a,b):
    a = a - a.mean(axis=-1,keepdims=True)
    b = b - b.mean(axis=-1,keepdims=True)
    den = np.linalg.norm(a,axis=-1)*np.linalg.norm(b,axis=-1)
    return np.divide((a*b).sum(axis=-1),den,out=np.zeros_like(den),where=den>1.e-10)


def summarize(p, inside):
    # Compare against a median profile of *observed* 8-neighbor boundary vertices.
    # Boundary controls use a leave-one-out template. Scores are descriptive only.
    reference = np.array([np.median(p[(~inside)&(np.arange(len(p))!=j),16:49],axis=0)
                          for j in range(len(p))])
    scores = np.array([cosine(reference,p[:,16+shift:49+shift]) for shift in range(-12,13)])
    aligned = scores[12]
    shifts = np.argmax(scores,axis=0)-12
    # A shifted profile may match a different sheet. Do not displace vertices to fit.
    def group(use):
        return dict(count=int(use.sum()),
                    center_correlation=float(np.median(aligned[use])),
                    negative=int(np.sum(aligned[use]<0)),
                    median_abs_shift=float(np.median(abs(shifts[use]))),
                    above_four=int(np.sum(abs(shifts[use])>4)),
                    correlation_at_minus_8=float(np.median(scores[4,use])),
                    correlation_at_plus_8=float(np.median(scores[20,use])),
                    flat=int(np.sum(np.ptp(p[use,16:49],axis=1)<1)),
                    median_contrast=float(np.median(np.ptp(p[use,16:49],axis=1))))
    return dict(proposed=group(inside),boundary=group(~inside))


def run(cache, fetch, out):
    validate_data(cache,fetch)
    values = []
    for name, region, inside, paths in coordinates(cache):
        p = sample(cache,name,paths)
        v = dict(scroll=name, component=region['id'],bbox_rc=region['bbox_rc'],**summarize(p,inside))
        values.append(v)
        print(name,region['id'],*(tuple(round(s[k],3) for k in ('count','center_correlation',
              'median_abs_shift','above_four','flat')) for s in (v['proposed'],v['boundary'])))
    out.mkdir(parents=True,exist_ok=True)
    (out/'profiles.json').write_text(json.dumps(values,indent=2,allow_nan=False)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache',type=Path,default=ROOT/'cache/data')
    parser.add_argument('--out',type=Path,default=ROOT/'run')
    parser.add_argument('--fetch',action='store_true',help='Also download the 36 public CT chunks if missing')
    args = parser.parse_args()
    run(args.cache,args.fetch,args.out)
