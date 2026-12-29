"""Verify output with the published vesuvius 0.2.4 TIFXYZ reader.

Supply a hash-pinned PyPI wheel. Import the unmodified reader and types modules
only. This avoids pulling in unrelated GPU and training packages. The wheel
itself is not part of this repository.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import tempfile
import zipfile
from experiment import ROOT, SAMPLES, read_item, np, pg, tifffile
from recto import run, load_mesh

SHA='d251c81b7b5e0bc1cc91589e9fdb6d795f71c4898161fa3b80e9fe52d27539a1'


def compare(loader, path):
    meta, x = load_mesh(path)
    mask = tifffile.imread(path/'mask.tif') > 0
    s = loader(path, load_mask=True, validate=True)
    s.use_stored_resolution()
    np.testing.assert_array_equal(s.valid_vertex_mask,mask)
    expected=x.copy()
    expected[~mask]=-1
    np.testing.assert_array_equal(np.stack((s._x,s._y,s._z),axis=2),expected)
    # On disk the scales are X,Y. The reader exposes row,column scale.
    np.testing.assert_allclose(s.get_scale_tuple(),meta['scale'][::-1],rtol=1.e-6)
    np.testing.assert_array_equal(s.full_resolution_shape,
                                  [int(n/f) for n,f in zip(x.shape[:2],meta['scale'][::-1])])
    assert s.uuid==meta['uuid'] and s.shape==x.shape[:2]
    return int(mask.sum())


def main(wheel,cache,out):
    if hashlib.sha256(wheel.read_bytes()).hexdigest()!=SHA:
        raise ValueError('Use the unmodified vesuvius-0.2.4-py3-none-any.whl from PyPI')
    result = dict(reader='vesuvius 0.2.4 · reader.py + types.py', wheel_sha256=SHA, outputs={})
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        mod = d/'from_wheel'
        mod.mkdir()
        (mod/'__init__.py').write_text('')
        with zipfile.ZipFile(wheel) as data:
            for name in ['types.py','reader.py']:
                (mod/name).write_bytes(data.read('vesuvius/tifxyz/'+name))
        sys.path.insert(0,str(d))
        from from_wheel.reader import read_tifxyz
        for item in SAMPLES:
            name = item['base'][:9]
            x = read_item(item,cache)
            summary = run(cache/item['base'],d/name,export=True)
            if summary['mesh_written']:
                count = compare(read_tifxyz,d/name/'proposal.tifxyz')
                assert count == int(pg.present(x).sum())+summary['point_counts']['review_proposal']
                result['outputs'][name] = count
        src = d/'sample'
        src.mkdir()
        r,c = np.indices((48,50))
        x = np.stack([c,r,c+r],axis=2).astype('f4')
        x[12:15,18:21] = -1
        for i,key in enumerate('xyz'):
            tifffile.imwrite(src/(key+'.tif'),x[...,i])
        mask = np.ones((96,100),'u1')*255
        mask[71,61]=0
        tifffile.imwrite(src/'mask.tif',mask)
        (src/'meta.json').write_text(json.dumps(dict(uuid='demo',scale=[.25,.5],type='seg',format='tifxyz')))
        run(src,d/'trial',export=True)
        count=compare(read_tifxyz,d/'trial/proposal.tifxyz')
        assert count==2399
        result['outputs']['control_with_finer_mask_and_zero_coords']=count
    out.mkdir(parents=True,exist_ok=True)
    print(result)
    (out/'interop.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('wheel',type=Path)
    args.add_argument('--cache',type=Path,default=ROOT/'cache/data')
    args.add_argument('--out',type=Path,default=ROOT/'run')
    opt=args.parse_args()
    main(opt.wheel,opt.cache,opt.out)
