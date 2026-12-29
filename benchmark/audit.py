"""Verify round trips on the five hash-pinned, unmasked meshes."""
from __future__ import annotations
import argparse
from collections import Counter
from pathlib import Path
import json
import tempfile
from experiment import ROOT, SAMPLES, read_item, np, pg, tifffile
from recto import run, load_mesh


def audit(cache):
    summary = {}
    with tempfile.TemporaryDirectory() as tree:
        for item in SAMPLES:
            name = item['base'][:9]
            x = read_item(item, cache)
            output = Path(tree)/name
            data = run(cache/item['base'],output,export=True)
            original = read_item(item, cache)
            assert np.array_equal(original,x,equal_nan=True)
            mask = tifffile.imread(output/'review-map.tif') == 3
            assert np.all(x[mask]==-1)
            if mask.any():
                meta,y = load_mesh(output/'proposal.tifxyz')
                assert np.array_equal(y[~mask],x[~mask],equal_nan=True)
                assert np.all(pg.present(y)[mask])
                assert np.sum(pg.present(y)) == np.sum(pg.present(x))+mask.sum()
            else:
                assert not (output/'proposal.tifxyz').exists()
            summary[name] = dict(components=data['component_counts'],sites=data['point_counts'],
                                 reasons=dict(Counter(f for c in data['components'] for f in c['flags'])),
                                 round_trip=bool(mask.any()),unchanged_input=True)
            print(name,summary[name])
    return summary


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=Path,default=ROOT/'cache/data')
    p.add_argument('--out',type=Path,default=ROOT/'run')
    a = p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/'real-audit.json').write_text(json.dumps(audit(a.cache),indent=2)+'\n')
