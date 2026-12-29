"""Create a small deterministic, entirely synthetic TIFXYZ practice grid."""
import sys
from pathlib import Path
import json
import numpy as np
import tifffile


def make(path):
    path.mkdir(parents=True,exist_ok=False)
    r,c=np.indices((64,96))
    x=np.stack([100+4*c,100+4*r,60+2*np.sin(.09*c)+.15*r],axis=2).astype('f4')
    x[10:14,10:15]=-1
    x[16:19,52:58]=-1
    x[30:47,66:83]=-1
    x[27:31,:5]=-1
    x[57,44]=-1
    mask=np.full((64,96),255,'u1')
    mask[57,44]=0
    for i,name in enumerate('xyz'):
        tifffile.imwrite(path/(name+'.tif'),x[...,i],metadata=None)
    tifffile.imwrite(path/'mask.tif',mask,metadata=None)
    info=dict(uuid='exercise',format='tifxyz',type='seg',scale=[.25,.25])
    (path/'meta.json').write_text(json.dumps(info,indent=2)+'\n')


if __name__=='__main__':
    if len(sys.argv)!=2:
        raise SystemExit('Usage: python src/example.py unused/path/to/example.tifxyz')
    make(Path(sys.argv[1]))
