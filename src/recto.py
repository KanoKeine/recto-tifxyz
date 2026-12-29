"""Read a TIFXYZ mesh, write a review log and optionally a separate proposal."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
from pathlib import Path
import uuid

import numpy as np
from scipy import ndimage
import tifffile
import papyrus_gap as pg

MARKS = {0: 'observed', 1: 'border_connected', 2: 'keep_empty', 3: 'review_proposal', 4: 'protected_by_mask'}
FIELDS = ('component','row','col','x','y','z','model_rms_voxels')
MAX_POINTS = 32_000_000


def digest(path):
    with path.open('rb') as stream:
        h = hashlib.sha256()
        for block in iter(lambda: stream.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def load_mesh(path):
    metadata = json.loads((path/'meta.json').read_text(encoding='utf8'))
    if metadata.get('format','tifxyz') != 'tifxyz' or metadata.get('type','seg') != 'seg':
        raise ValueError('Expected a tifxyz segmentation')
    step = np.asarray(metadata['scale'], dtype=float)
    if step.shape != (2,) or not np.all(np.isfinite(step) & (step > 0)):
        raise ValueError('Expected two positive scale values')
    channels = []
    for c in 'xyz':
        with tifffile.TiffFile(path/f'{c}.tif') as f:
            if len(f.pages) != 1:
                raise ValueError('Expected a single page per channel')
            page = f.pages[0]
            if (len(page.shape) != 2 or min(page.shape) < 5 or page.dtype.kind != 'f'
                    or page.dtype.itemsize != 4 or np.prod(page.shape) > MAX_POINTS):
                raise ValueError('Expected 2D float32 channels within supported size')
            channels.append(page.asarray())
    if len({(q.shape, q.dtype) for q in channels}) != 1:
        raise ValueError('Channel shapes or data types differ')
    xyz = np.stack(channels,axis=-1)
    if not pg.present(xyz).any():
        raise ValueError('Mesh contains no valid positions')
    return metadata, xyz


def protected_cells(path, shape):
    """Treat zero mask cells as a veto. A finer mask must agree over the entire block."""
    file = path/'mask.tif'
    if (path/'mask.tiff').exists() or (path/'mask.png').exists():
        raise ValueError('Unsupported mask sidecar. Expected only mask.tif')
    if not file.exists():
        return np.zeros(shape,bool)
    with tifffile.TiffFile(file) as tif:
        page = tif.pages[0]
        if len(page.shape)!=2 or page.dtype.kind not in 'bui' or np.prod(page.shape)>MAX_POINTS*4:
            raise ValueError('Expected a 2D integer mask within supported size')
        h,w = page.shape
        if h%shape[0] or w%shape[1]:
            raise ValueError('The mask grid is not an integer multiple of the XYZ grid')
        veto = page.asarray() == 0
    return veto.reshape(shape[0],h//shape[0],shape[1],w//shape[1]).any(axis=(1,3))


def inspect(x, max_area=pg.MAX_AREA, protected=None):
    if not isinstance(max_area,int) or not 1 <= max_area <= pg.MAX_AREA:
        raise ValueError('Check the maximum hole size')
    if protected is None:
        protected = np.zeros(x.shape[:2],bool)
    if protected.shape != x.shape[:2] or protected.dtype != bool:
        raise ValueError('Invalid protection mask')
    valid = pg.present(x) & ~protected
    ids, n = ndimage.label(~valid, structure=pg.SQUARE)
    areas = np.bincount(ids.ravel(), minlength=n+1)
    h,w = valid.shape
    labels = np.zeros_like(ids, dtype=np.uint8)
    labels[~valid] = 2
    proposals = x.copy()
    components, records = [], []
    for k, (rows, cols) in enumerate(ndimage.find_objects(ids), start=1):
        area = int(areas[k])
        edge = rows.start == 0 or cols.start == 0 or rows.stop == h or cols.stop == w
        region = dict(id=k, cells=area, bbox_rc=[rows.start,cols.start,rows.stop,cols.stop],
                      flags=[], result='keep_empty')
        components.append(region)
        if edge:
            labels[rows,cols][ids[rows,cols]==k] = 1
            region.update(result='border_connected',flags=['connected_to_outside'])
            continue
        if np.any(protected[rows,cols] & (ids[rows,cols]==k)):
            region.update(result='protected_by_mask',flags=['protected_by_mask'])
            continue
        if area > max_area:
            region['flags'].append('area_limit')
            continue
        r,c = max(0,rows.start-8),max(0,cols.start-8)
        window = np.s_[r:min(h,rows.stop+8),c:min(w,cols.stop+8)]
        # Each fit is made from the original mesh, never from earlier proposals.
        context = x[window].astype(float)
        m = ids[window] == k
        if not np.all(context[m] == -1):
            region['flags'].append('unknown_sentinel')
            continue
        context[~pg.present(context) | protected[window]] = -1
        try:
            q,u,_ = pg.predict(context,m)
            d = pg.diagnostics(context,m,q,u)
            flags = pg.review_flags(d)
            region['flags'] = flags
            if 'invalid_diagnostics' not in flags:
                region['diagnostics'] = d
            if flags:
                continue
            rounded = q.astype(x.dtype)
            after = pg.diagnostics(context,m,rounded,u)
            if pg.review_flags(after):
                region['flags'].append('precision_loss')
                continue
        except (ValueError,np.linalg.LinAlgError,FloatingPointError) as exc:
            region['flags'].append(str(exc))
            continue
        labels[window][m] = 3
        proposals[window][m] = rounded
        region['result'] = 'review_proposal'
        for (i,j),p,s in zip(np.argwhere(m), rounded, u):
            records.append((k,int(i)+r,int(j)+c,*map(float,p),float(s)))
    labels[protected]=4
    if not np.array_equal(x[labels!=3], proposals[labels!=3], equal_nan=True):
        raise RuntimeError('An original point was altered')
    return proposals, labels, components, records


def write_channel(path, channel):
    tifffile.imwrite(path,channel,photometric='minisblack',metadata=None)
    written = tifffile.imread(path)
    if channel.dtype != written.dtype or not np.array_equal(written,channel,equal_nan=True):
        raise OSError(f'Could not validate {path.name}')


def candidate_digests(records):
    """Pin each component to the checked pixel coordinates and float32 predictions."""
    state = {}
    for component,row,col,x,y,z,_ in records:
        h = state.setdefault(str(component),hashlib.sha256())
        h.update(np.asarray([row,col],dtype='<u4').tobytes())
        h.update(np.asarray([x,y,z],dtype='<f4').tobytes())
    return {k:h.hexdigest() for k,h in state.items()}


def select_for_review(previous, selected, hashes, max_area, x, proposals, labels, parts, records):
    """A decision on one trace cannot silently transfer to another or a changed fit."""
    report = json.loads(Path(previous).read_text(encoding='utf8'))
    if (report.get('schema') != 1 or report.get('input_sha256') != hashes
            or report.get('area_limit') != max_area):
        raise ValueError('Input version or area limit has changed. Inspect the mesh again.')
    if (not selected or len(set(selected)) != len(selected)
            or any(type(v) is not int or v<=0 for v in selected)):
        raise ValueError('Select distinct positive component IDs')
    actual = candidate_digests(records)
    for i in selected:
        key = str(i)
        if key not in actual or report.get('proposal_sha256',{}).get(key) != actual[key]:
            raise ValueError('Selected gap is absent, changed or withheld')
    choice = set(selected)
    keep = []
    for rec in records:
        component,row,col = rec[:3]
        if component in choice:
            keep.append(rec)
        else:
            proposals[row,col] = x[row,col]
            labels[row,col] = 2
    for p in parts:
        if p['result'] == 'review_proposal' and p['id'] not in choice:
            p['result'] = 'keep_empty'
            p['flags'].append('not_selected')
    return keep


def run(src, output, export=False, max_area=pg.MAX_AREA, previous=None, selected=None):
    src, output = Path(src).resolve(strict=True), Path(output).resolve()
    if output == src or output.is_relative_to(src) or output.exists():
        raise ValueError('Select an unused output directory outside the original mesh')
    files = ('meta.json','x.tif','y.tif','z.tif')
    inputs = files+(('mask.tif',) if (src/'mask.tif').is_file() else ())
    hashes = {f:digest(src/f) for f in inputs}
    info, x = load_mesh(src)
    protected = protected_cells(src,x.shape[:2])
    proposals, labels, parts, records = inspect(x,max_area,protected)
    if previous is not None or selected is not None:
        if not previous or not selected:
            raise ValueError('Use --from-review and --only together')
        records = select_for_review(previous,selected,hashes,max_area,x,proposals,labels,parts,records)
    if ((src/'mask.tif').is_file() != ('mask.tif' in inputs)
            or any(digest(src/f) != hashes[f] for f in inputs)):
        raise RuntimeError('The input changed during the audit')
    output.mkdir(parents=True, exist_ok=False)
    write_channel(output/'review-map.tif',labels)
    with (output/'proposals.csv').open('x', newline='', encoding='utf8') as f:
        writer = csv.writer(f)
        writer.writerow(FIELDS)
        writer.writerows(records)
    summary = dict(schema=1, units='voxel', index='zero based (row,col), bounding box ends exclusive',
                   caution='Inferred XYZ only. Compare against CT before accepting any proposal.',
                   input_sha256=hashes, proposal_sha256=candidate_digests(records),
                   selected_ids=selected, shape=list(labels.shape), area_limit=max_area, map_key=MARKS,
                   point_counts={v:int(np.sum(labels==k)) for k,v in MARKS.items()},
                   component_counts={v:sum(q['result']==v for q in parts) for v in list(MARKS.values())[1:]},
                   components=parts, mesh_written=False)
    if export and records:
        folder = output/'proposal.tifxyz'
        folder.mkdir()
        visible = pg.present(proposals) & ~protected
        kept = proposals[visible]
        write_channel(folder/'mask.tif',visible.astype(np.uint8)*255)
        meta = dict(format='tifxyz',type='seg',scale=info['scale'],
                    uuid=str(uuid.uuid4()),bbox=[kept.min(axis=0).tolist(),kept.max(axis=0).tolist()])
        for n,c in enumerate('xyz'):
            write_channel(folder/f'{c}.tif',proposals[...,n])
        (folder/'meta.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n')
        summary.update(mesh_written=True,output_sha256={f:digest(folder/f) for f in files+('mask.tif',)},
                       omitted_metadata=sorted(set(info)-set(meta)),
                       note='New geometry only. Ancillary files and cached metrics were not copied.')
    (output/'review.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='Existing folder containing meta.json and x,y,z TIFFs')
    parser.add_argument('out', type=Path, help='Fresh folder outside the input')
    parser.add_argument('--export-review-mesh', action='store_true',
                        help='Make a separate TIFXYZ proposal only if at least one gap passes')
    parser.add_argument('--max-area',type=int,default=pg.MAX_AREA,help='1 to 128 sites (inclusive)')
    parser.add_argument('--from-review',type=Path,help='Previous review.json for these exact inputs')
    parser.add_argument('--only',type=int,nargs='+',help='Only keep these previously reviewed component IDs')
    args = parser.parse_args()
    try:
        summary = run(args.input,args.out,args.export_review_mesh,args.max_area,args.from_review,args.only)
    except (OSError,ValueError,KeyError,TypeError,RuntimeError) as exc:
        parser.error(str(exc))
    print(json.dumps({k:summary[k] for k in ('component_counts','point_counts','mesh_written')}))
