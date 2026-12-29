from __future__ import annotations
import csv
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import tifffile

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import papyrus_gap as pg
import recto


def grid(h=46,w=51):
    r,c = np.indices((h,w))
    return np.stack([3*c+r,4*r,2*c+r+20],axis=2).astype('f4')


def write(folder,x,mask=None):
    folder.mkdir()
    for i,k in enumerate('xyz'):
        tifffile.imwrite(folder/(k+'.tif'),x[...,i],metadata=None)
    if mask is not None:
        tifffile.imwrite(folder/'mask.tif',mask,photometric='minisblack',metadata=None)
    info=dict(format='tifxyz',type='seg',uuid='example',scale=[.1,.25],area_vx2=999)
    (folder/'meta.json').write_text(json.dumps(info))


class Geometry(unittest.TestCase):
    def setUp(self):
        self.truth=grid()
        self.m=np.zeros(self.truth.shape[:2],bool)
        self.m[15:23,23:33]=True
        self.m[16:20,29:32]=False
        self.x=self.truth.copy()
        self.x[self.m]=-1

    def test_plane_and_centroid(self):
        q,u,mat=pg.predict(self.x,self.m)
        np.testing.assert_allclose(q,self.truth[self.m],atol=1e-7)
        self.assertTrue(np.max(u)<1.e-4)
        self.assertTrue(pg.present(self.x)[0,0])
        self.assertEqual(pg.review_flags(pg.diagnostics(self.x,self.m,q,u)),[])

    def test_never_reads_hidden_values(self):
        baseline=pg.predict(self.x,self.m)
        rng=np.random.default_rng(44)
        for value in [np.nan, np.inf, 1.e12, rng.random((int(self.m.sum()),3))]:
            poisoned=self.x.copy()
            poisoned[self.m]=value
            for a,b in zip(baseline,pg.predict(poisoned,self.m)):
                np.testing.assert_array_equal(a,b)

    def test_rigid_transform(self):
        x=self.truth.astype(float)+150
        x[...,2]+=2*np.sin(x[...,0]/11)
        q,u,g=pg.predict(x,self.m)
        matrix=np.array([[.6,.8,0],[-.8,.6,0],[0,0,1]])
        transformed=x@matrix+500
        new,v,new_g=pg.predict(transformed,self.m)
        np.testing.assert_allclose(new,q@matrix+500,atol=1e-6)
        np.testing.assert_allclose(v,u,atol=1e-6)
        np.testing.assert_allclose(g,new_g,atol=1e-8)

    def test_flip_and_rotation(self):
        x=self.truth.astype(float)
        x[...,1]+=.25*np.cos(x[...,2]/2)
        original,_,_=pg.predict(x,self.m)
        x0=x.copy()
        x0[self.m]=original
        for i in (1,2,3):
            for op in (lambda a:np.rot90(a,i),lambda a:np.fliplr(np.rot90(a,i))):
                turned,k=op(x),op(self.m)
                p,_,_=pg.predict(turned,k)
                np.testing.assert_allclose(p,op(x0)[k],atol=2e-6)

    def test_refuse_exterior_and_diagonal_leaks(self):
        x=grid()
        for i in range(17):x[i,i]=-1
        q,labels,parts,records=recto.inspect(x)
        self.assertEqual(records,[])
        self.assertEqual(parts[0]['result'],'border_connected')
        self.assertEqual(int((labels==1).sum()),17)
        np.testing.assert_array_equal(q,x)

    def test_unknown_sentinel_and_tight_collar(self):
        x=grid()
        x[5,5]=-1
        x[5,7]=-1
        x[12,14]=[-1,100,100]
        x[15,18]=[2,2,np.nan]
        x[1,28]=-1
        q,labels,parts,records=recto.inspect(x)
        np.testing.assert_array_equal(q,x)
        self.assertEqual(len(records),0)
        self.assertEqual(sum('unknown_sentinel' in p['flags'] for p in parts),2)
        self.assertEqual(sum('Needs two intact rings' in p['flags'] for p in parts),2)

    def test_oversize_and_disconnected(self):
        x=grid()
        x[5:30,20:45]=-1
        self.assertEqual(recto.inspect(x)[2][0]['flags'],['area_limit'])
        with self.assertRaises(ValueError):recto.inspect(x,0)
        with self.assertRaises(ValueError):recto.inspect(x,129)
        m=self.m.copy()
        m[14,10]=True
        with self.assertRaises(ValueError):pg.predict(self.truth,m)
        with self.assertRaises(ValueError):pg.predict(self.truth,m.astype('u1'))
        with self.assertRaises(ValueError):pg.predict(x,x[...,0]<0)

    def test_diagnostic_rejection(self):
        q,u,_=pg.predict(self.x,self.m)
        q[15] += [92,14,-51]
        flags=pg.review_flags(pg.diagnostics(self.x,self.m,q,u))
        self.assertIn('irregular_step',flags)
        self.assertIn('sharp_turn',flags)
        self.assertIn('uncertain',pg.review_flags(pg.diagnostics(self.x,self.m,q,np.full_like(u,7.))))
        with self.assertRaises(ValueError):
            pg.diagnostics(self.x*0,self.m,q,u)

    def test_masked_values_are_never_evidence(self):
        x=grid()
        x[8:10,19:20]=-1
        hidden=np.zeros(x.shape[:2],bool)
        hidden[12,20]=True
        q,labels,parts,records=recto.inspect(x,protected=hidden)
        self.assertEqual(len(records),2)
        self.assertEqual(labels[12,20],4)
        other=x.copy()
        other[hidden]=1.e7
        self.assertEqual(records,recto.inspect(other,protected=hidden)[-1])
        hidden[9,18]=True
        self.assertEqual(recto.inspect(x,protected=hidden)[-1],[])

    def test_two_gaps_no_propagation(self):
        x=grid()
        x[20,12]=-1
        x[20,15]=-1
        q,labels,parts,records=recto.inspect(x)
        self.assertEqual(len(records),2)
        self.assertEqual(len(parts),2)
        self.assertEqual(int((labels==3).sum()),2)
        np.testing.assert_allclose(q,grid(),atol=1.e-5)


class Files(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.d=Path(self.temp.name)
        self.x=grid(42,54)
        self.x[12:15,21:24]=-1
        self.src=self.d/'sample.tifxyz'
        self.dst=self.d/'review'

    def test_audit_only(self):
        write(self.src,self.x)
        before={p.name:p.read_bytes() for p in self.src.iterdir()}
        s=recto.run(self.src,self.dst)
        self.assertFalse(s['mesh_written'])
        self.assertEqual(s['point_counts']['review_proposal'],9)
        self.assertEqual(before,{p.name:p.read_bytes() for p in self.src.iterdir()})
        self.assertFalse((self.dst/'proposal.tifxyz').exists())
        with (self.dst/'proposals.csv').open() as stream:
            rows=list(csv.DictReader(stream))
            self.assertEqual(len(rows),9)
        with self.assertRaises(ValueError):recto.run(self.src,self.dst)
        with self.assertRaises(ValueError):recto.run(self.src,self.src/'results')
        with self.assertRaises(ValueError):recto.run(self.src,self.src)

    def test_ancillary_mask_at_multiple_scales(self):
        for f in (1,2,3):
            src=self.d/f'source-{f}'
            mask=np.ones((42*f,54*f),'u1')*255
            mask[28*f+f-1,14*f]=0
            write(src,self.x,mask)
            dst=self.d/f'out-{f}'
            audit=recto.run(src,dst,True)
            self.assertEqual(audit['point_counts']['protected_by_mask'],1)
            self.assertEqual(audit['point_counts']['review_proposal'],9)
            output=dst/'proposal.tifxyz'
            info,xyz=recto.load_mesh(output)
            self.assertNotEqual(info['uuid'],'example')
            self.assertEqual(info['scale'],[.1,.25])
            self.assertNotIn('area_vx2',info)
            np.testing.assert_array_equal(xyz,grid(42,54))
            self.assertEqual(tifffile.imread(output/'mask.tif')[28,14],0)
            self.assertEqual(tifffile.imread(output/'mask.tif')[0,0],255)
            self.assertEqual(set(audit['output_sha256']),{p.name for p in output.iterdir()})

    def test_nonmatching_mask_and_no_export(self):
        write(self.src,self.x,np.ones((42,41),'u1'))
        with self.assertRaises(ValueError):recto.run(self.src,self.dst,True)
        self.assertFalse(self.dst.exists())
        tifffile.imwrite(self.src/'mask.tif',np.ones((42,54),'u1'))
        s=recto.run(self.src,self.dst,True,8)
        self.assertFalse(s['mesh_written'])
        self.assertFalse((self.dst/'proposal.tifxyz').is_dir())

    def test_selected_component_replays_and_rejects_id_drift(self):
        self.x[33,40]=-1
        write(self.src,self.x)
        first=recto.run(self.src,self.dst)
        self.assertEqual(set(first['proposal_sha256']),{'1','2'})
        previous=self.dst/'review.json'
        for choice in [[],[1,1],[0],[1,-1],[8],[True]]:
            with self.assertRaises(ValueError):
                recto.run(self.src,self.d/'new',True,previous=previous,selected=choice)
        with self.assertRaises(ValueError):
            recto.run(self.src,self.d/'new',True,10,previous=previous,selected=[2])
        out=self.d/'new'
        result=recto.run(self.src,out,True,previous=previous,selected=[2])
        _,repaired=recto.load_mesh(out/'proposal.tifxyz')
        self.assertEqual(result['point_counts']['review_proposal'],1)
        self.assertTrue((repaired[12:15,21:24]==-1).all())
        np.testing.assert_array_equal(repaired[33,40],grid(42,54)[33,40])
        first['proposal_sha256']['2']='0'*64
        previous.write_text(json.dumps(first))
        with self.assertRaises(ValueError):
            recto.run(self.src,self.d/'mismatch',True,previous=previous,selected=[2])
        tifffile.imwrite(self.src/'mask.tif',np.ones(self.x.shape[:2],'u1')*255)
        with self.assertRaises(ValueError):
            recto.run(self.src,self.d/'other',True,previous=previous,selected=[1])

    def test_stacked_mask_uses_first_image(self):
        masks=np.ones((2,42,54),'u1')
        masks[0,15,22]=0
        write(self.src,self.x,masks)
        s=recto.run(self.src,self.dst,True)
        self.assertFalse(s['mesh_written'])
        self.assertEqual(s['point_counts']['protected_by_mask'],1)
        self.assertEqual(s['point_counts']['keep_empty'],9)

    def test_invalid_dtype_and_invalid_scale(self):
        write(self.src,self.x.astype('i4'))
        with self.assertRaises(ValueError):recto.load_mesh(self.src)
        (self.src/'meta.json').write_text('{"scale":[0,1]}')
        with self.assertRaises(ValueError):recto.load_mesh(self.src)


if __name__=='__main__':
    unittest.main()
