"""Extract local CT surfaces and XY sections. No download without --fetch."""
from __future__ import annotations
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen
import argparse
import base64
import hashlib
import json
import struct
import zlib

from experiment import ROOT, BUCKET, pg, ndi, np
from cases import cases, limits, base, ordered_points, required_chunks, names, RADIUS


def available(cache,fetch):
    manifest=json.loads((ROOT/'benchmark/panels.json').read_text())
    for k,item in manifest.items():
        f=(cache/k).resolve()
        if not f.is_relative_to(cache.resolve()) or not k.startswith('PHerc'):
            raise ValueError('Invalid CT path')
        if not f.is_file() and fetch:
            if not 0<item['bytes']<2400000:
                raise ValueError('Unexpected size')
            with urlopen(BUCKET+quote(k),timeout=90) as stream:
                data=stream.read(item['bytes']+1)
            if hashlib.sha256(data).hexdigest()!=item['sha256']:
                raise ValueError('Unexpected CT content')
            f.parent.mkdir(parents=True,exist_ok=True)
            with f.open('xb') as out:
                out.write(data)
        if not f.is_file() or hashlib.sha256(f.read_bytes()).hexdigest()!=item['sha256']:
            raise FileNotFoundError('Missing or changed data: '+k)
    return set(manifest)


def volume(case,cache):
    lower,upper=limits(case)
    folder=cache/base(case['scroll'])
    meta=json.loads((folder/'0/.zarray').read_text())
    details=json.loads((folder/'.zattrs').read_text())['multiscales'][0]
    assert meta['chunks']==[128]*3 and meta['dtype']=='|u1' and meta['order']=='C'
    assert meta['filters'] is None and meta['zarr_format']==2 and meta['dimension_separator']=='/'
    assert [a['name'] for a in details['axes']]==['z','y','x']
    assert details['datasets'][0]['path']=='0'
    for trans in details['datasets'][0]['coordinateTransformations']:
        assert trans['type'] in ('scale','translation')
        assert trans.get('scale',[1]*3)==[1]*3 and trans.get('translation',[0]*3)==[0]*3
    low,high=lower[::-1],upper[::-1]+1
    if np.any(low<0) or np.any(high>meta['shape']):
        raise ValueError('Section outside volume')
    size=high-low
    if np.prod(size)>43000000:
        raise ValueError('Choose a smaller ROI')
    cube=np.full(tuple(size),-1,'i2')
    for z,y,x in required_chunks(case):
        raw=(folder/'0'/str(z)/str(y)/str(x)).read_bytes()
        if meta['compressor']:
            from numcodecs import get_codec
            raw=get_codec(meta['compressor']).decode(raw)
        data=np.frombuffer(raw,dtype='u1').reshape(128,128,128)
        start=np.array([z,y,x])*128
        first=np.maximum(low,start)
        last=np.minimum(high,start+128)
        region=tuple(slice(int(a),int(b)) for a,b in zip(first-low,last-low))
        crop=tuple(slice(int(a),int(b)) for a,b in zip(first-start,last-start))
        cube[region]=data[crop]
    return cube,lower


def extract(case,cache):
    cube,origin=volume(case,cache)
    x,y,z=(case['center']-origin).tolist()
    n=RADIUS
    section=cube[z,y-n:y+n+1,x-n:x+n+1]
    if section.shape!=(2*n+1,2*n+1) or np.any(section<0):
        raise ValueError('Incomplete XY crop')
    # One common window per group, derived from the raw XY plane.
    lo,hi=np.percentile(section,[1,99])
    if hi-lo<5:
        lo,hi=0,255
    def gray(v):
        return np.rint(8+239*np.clip((v-lo)/(hi-lo),0,1)).astype('u1')
    views={}
    for k,tile in case['tiles'].items():
        keep,points=ordered_points(tile)
        coords=(points[keep]-origin)[:,::-1]
        a,b=np.floor(coords).astype(int),np.ceil(coords).astype(int)
        for bits in np.ndindex(2,2,2):
            if np.any(cube[tuple(np.where(bits,a,b).T)]<0):
                raise ValueError('Missing neighbor during sampling')
        result=np.zeros(keep.shape,'u1')
        result[keep]=gray(ndi.map_coordinates(cube,coords.T,output=np.float64,order=1,prefilter=False))
        views[k]=result
    return gray(section),views,[float(lo),float(hi)]


def contours(tile,center):
    # Intersect both triangles of each valid quad with a plane at fixed scan Z.
    lines=[]
    valid=pg.present(tile)
    for i,j in np.ndindex(tile.shape[0]-1,tile.shape[1]-1):
        if not valid[i:i+2,j:j+2].all():
            continue
        a,b,c,d=tile[i,j],tile[i+1,j],tile[i+1,j+1],tile[i,j+1]
        for tri in ((a,b,c),(c,d,a)):
            hits=[]
            for k in range(3):
                p,q=tri[k],tri[(k+1)%3]
                lo,hi=p[2],q[2]
                if min(lo,hi)<=center[2]<max(lo,hi):
                    t=(center[2]-lo)/(hi-lo)
                    pt=(p+t*(q-p))[:2]-center[:2]+RADIUS+.5
                    hits.append([round(float(x),3) for x in pt])
            if len(hits)==2:
                lines.append(hits)
    return lines


def png(field):
    """Serialize the numerical grayscale plot without resampling."""
    def chunk(key,data):
        return struct.pack('>I',len(data))+key+data+struct.pack('>I',zlib.crc32(key+data))
    h,w=field.shape
    assert field.dtype==np.uint8
    payload=b''.join(b'\x00'+row.tobytes() for row in field)
    return (b'\x89PNG\r\n\x1a\n'+chunk(b'IHDR',struct.pack('>IIBBBBB',w,h,8,0,0,0,0))
            +chunk(b'IDAT',zlib.compress(payload,9))+chunk(b'IEND',b''))


def run(cache,records,out,fetch):
    manifest=available(cache,fetch)
    keys=set()
    data=[]
    rows=json.loads((records/'trials.json').read_text())
    out.mkdir(parents=True,exist_ok=True)
    for case in cases(cache,rows):
        keys.update(names(case))
        assert keys<=manifest
        section,views,window=extract(case,cache)
        stem=case['scroll']+'-'+case['kind']+'-'+case['tag']
        lines={k:contours(tile,case['center']) for k,tile in case['tiles'].items()}
        for k,arr in {**views,'xy':section}.items():
            (out/(stem+'-'+k+'.png')).write_bytes(png(arr))
        keep={k:case[k] for k in ('scroll','kind','tag','flags','info')}
        data.append(dict(**keep,stem=stem,center=case['center'].tolist(),lines=lines,window=window,
                         hidden_in_window=int(case['selected'].sum())))
        print(stem,window,[len(v) for v in lines.values()],flush=True)
    assert keys==manifest and len(data)==13
    (out/'index.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=Path,default=ROOT/'cache/data')
    p.add_argument('--records',type=Path,default=ROOT/'reports')
    p.add_argument('--out',type=Path,default=ROOT/'run/panels')
    p.add_argument('--fetch',action='store_true',help='Download hash-pinned CT crops if missing')
    a=p.parse_args()
    run(a.cache,a.records,a.out,a.fetch)
