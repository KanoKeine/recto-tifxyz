"""Select holdout and natural examples before extracting the paired CT panels."""
from __future__ import annotations
from experiment import (ROOT,SAMPLES,read_item,draw,footprints,pg,radial,finite_difference,
                        np,ndi,json)
from profiles import VOL
from recto import inspect

VOLUMES={**VOL,
    'PHerc0841':'20250821151531-9.366um-1.2m-113keV-masked.zarr/',
    'PHerc0211':'20250821151803-9.362um-1.2m-113keV-masked.zarr/'}
SPAN=4
RADIUS=80


def select(rows):
    """Lower median and maximum mean error per reserved scroll, then worst kept vertex."""
    rank=lambda d:d['methods']['gap']['mean']
    out={}
    for item in SAMPLES[2:]:
        scroll=item['base'][:9]
        all_rows=sorted([r for r in rows if r['scroll']==scroll],key=rank)
        if len(all_rows)!=64:
            raise ValueError('Expected 64 tests on each evaluation mesh')
        out[scroll]=[(all_rows[31],'median'),(all_rows[-1],'max')]
    pool=[r for r in rows if r['scroll'] in out and not r['flags']]
    worst=max(pool,key=lambda d:d['methods']['gap']['peak'])
    if not any(q==worst for q,_ in out[worst['scroll']]):
        out[worst['scroll']].append((worst,'peak'))
    return out


def patch(name,kind,raw,mask,tag,info,truth=None):
    fit,u,_=pg.predict(raw,mask)
    flags=pg.review_flags(pg.diagnostics(raw,mask,fit,u))
    if truth is not None:
        assert info['flags']==flags
    estimates={'input':raw,'harmonic':raw.copy(),'cubic':raw.copy(),'gap':raw.copy()}
    estimates['harmonic'][mask]=finite_difference(raw,mask,'harmonic')
    estimates['cubic'][mask]=radial(raw,mask,4,'cubic')
    estimates['gap'][mask]=fit
    if truth is not None:
        estimates['reference']=truth
        err=np.linalg.norm(fit-truth[mask],axis=1)
        np.testing.assert_allclose(err.mean(),info['methods']['gap']['mean'],atol=1e-6)
    sites=np.argwhere(mask)
    ij=sites[np.argmin(np.sum((sites-sites.mean(axis=0))**2,axis=1))]
    i,j=ij
    h,w=mask.shape
    if min(i,j,h-i-1,w-j-1)<SPAN:
        raise ValueError('Patch too near the edge')
    box=np.s_[i-SPAN:i+SPAN+1,j-SPAN:j+SPAN+1]
    tiles={k:x[box].copy() for k,x in estimates.items()}
    center=np.rint(fit[np.flatnonzero((sites==ij).all(axis=1))[0]]).astype(int)
    return dict(scroll=name,kind=kind,tag=tag,info=info,tiles=tiles,
                selected=mask[box].copy(),center=center,flags=flags)


def cases(cache,records):
    selected=select(records)
    masks=footprints(read_item(SAMPLES[1],cache))
    for item in SAMPLES:
        name=item['base'][:9]
        x=read_item(item,cache)
        if name in selected:
            for at,truth,obs,m in draw(x,name,masks,16):
                for info,kind in selected[name]:
                    if at['trial']==info['trial'] and at['area']==info['area']:
                        assert all(info[k]==v for k,v in at.items())
                        yield patch(name,kind,obs,m,str(at['trial'])+'-'+str(at['area']),info,truth)
        if name in VOL:
            _,_,parts,_=inspect(x)
            ids,_=ndi.label(~pg.present(x),pg.SQUARE)
            for region in parts:
                if region['result']!='review_proposal':
                    continue
                y0,x0,y1,x1=region['bbox_rc']
                region_slice=np.s_[max(y0-8,0):y1+8,max(x0-8,0):x1+8]
                m=ids[region_slice]==region['id']
                yield patch(name,'natural',x[region_slice].astype(float),m,str(region['id']),region)


def base(name):
    return name+'/volumes/'+VOLUMES[name]


def limits(case):
    cloud=np.vstack([q[pg.present(q)] for q in case['tiles'].values()])
    c=case['center']
    if np.max(np.abs(cloud-c))>245:
        raise ValueError('Crop is too large')
    lower=np.minimum(np.floor(cloud.min(axis=0)).astype(int)-1,c-[RADIUS,RADIUS,0])
    upper=np.maximum(np.ceil(cloud.max(axis=0)).astype(int)+1,c+[RADIUS,RADIUS,0])
    return lower,upper


def chunk_keys(case):
    a,b=limits(case)
    for z in range(a[2]//128,b[2]//128+1):
        for y in range(a[1]//128,b[1]//128+1):
            for x in range(a[0]//128,b[0]//128+1):
                yield (z,y,x)


def names(case):
    root=base(case['scroll'])
    return [root+'.zattrs',root+'0/.zarray']+[root+f'0/{z}/{y}/{x}' for z,y,x in required_chunks(case)]


def ordered_points(tile):
    """Bilinear samples on complete grid quads. Missing quads remain empty."""
    side=2*RADIUS+1
    t=np.linspace(0.,2*SPAN,side)
    yy,xx=np.meshgrid(t,t,indexing='ij')
    y0=np.minimum(yy.astype(int),tile.shape[0]-2)
    x0=np.minimum(xx.astype(int),tile.shape[1]-2)
    v,u=(yy-y0)[...,None],(xx-x0)[...,None]
    values=[]
    keep=np.ones(yy.shape,bool)
    for row,col,w in [(0,0,(1-v)*(1-u)),(0,1,(1-v)*u),(1,0,v*(1-u)),(1,1,v*u)]:
        points=tile[y0+row,x0+col]
        keep &= pg.present(points)
        values.append(points*w)
    return keep,sum(values)


def required_chunks(case):
    chunks=set()
    for tile in case['tiles'].values():
        keep,xyz=ordered_points(tile)
        v=xyz[keep,::-1]
        low,high=np.floor(v).astype('i4'),np.ceil(v).astype('i4')
        a,b=low//128,high//128
        def use(kk):
            if not len(kk):return
            # Hash 3-D indices without making a large Python tuple list.
            assert int(kk.min())>=0 and int(kk.max())<65536
            keys=kk[:,0].astype('i8')*2**32+kk[:,1].astype('i8')*65536+kk[:,2]
            for k in np.unique(keys):chunks.add((int(k>>32),int((k>>16)&65535),int(k&65535)))
        use(a)
        changed=(a!=b).any(axis=1)
        for bits in np.ndindex(2,2,2):
            use(np.where(bits,b[changed],a[changed]))
    x,y,z=map(int,case['center'])
    for j in range((y-RADIUS)//128,(y+RADIUS)//128+1):
        for i in range((x-RADIUS)//128,(x+RADIUS)//128+1):
            chunks.add((z//128,j,i))
    return sorted(chunks)
