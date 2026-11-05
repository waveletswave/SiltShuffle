"""Synthetic regression tests only; no North Inlet observations included."""
from pathlib import Path
import hashlib
import json
import subprocess
import sys
import tempfile
import unittest

import fiona
import numpy as np
import rasterio
from rasterio.transform import from_origin, Affine
from shapely.geometry import Polygon, mapping
from audit_marsh import raster_audit, alignment, sample_windows
from vector_audit import audit_vector


def raster(path, array, transform=None, crs='EPSG:26917', nodata=-9999., mask=None, scale=1., offset=0.):
    with rasterio.open(path,'w',driver='GTiff',height=array.shape[0],width=array.shape[1],count=1,dtype=array.dtype,
                       transform=transform or from_origin(650000,3690000,2,2),crs=crs,nodata=nodata) as dst:
        dst.write(array,1); dst.scales=[scale]; dst.offsets=[offset]
        if mask is not None: dst.write_mask(mask)


class AuditTests(unittest.TestCase):
    def test_zero_nodata_nan_scaling(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); p=root/'x.tif'
            raster(p,np.array([[0,1,-9999],[2,np.nan,3]],dtype='float32'),scale=2.,offset=10.)
            r=raster_audit(p,root,True); b=r['bands'][0]
            self.assertEqual(b['full_valid_pixels'],4)
            self.assertEqual(b['full_zero_pixels'],1)
            self.assertEqual(b['raw_full_mean'],1.5)
            self.assertEqual(b['scaled_full_mean'],13.)
            self.assertEqual(b['projected_valid_area_m2'],16.)
            self.assertEqual(b['sample_valid_pixels'],4)

    def test_internal_mask_retains_zero(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); p=root/'x.tif'
            raster(p,np.array([[0,2],[3,4]],dtype='float32'),nodata=None,mask=np.array([[255,0],[255,255]],dtype='uint8'))
            b=raster_audit(p,root,True)['bands'][0]
            self.assertEqual(b['full_valid_pixels'],3)
            self.assertEqual(b['full_zero_pixels'],1)
            self.assertIn('per_dataset',b['mask_flags'])

    def test_grid_alignment(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); a=np.ones((2,2),dtype='float32')
            t=from_origin(650000,3690000,2,2)
            paths=[root/'WV2_AGB_WDRVI_masked.tif',root/'offset.tif',root/'half.tif']
            for p,tr in zip(paths,[t,t*Affine.translation(3,2),t*Affine.translation(.5,0)]): raster(p,a,transform=tr)
            rows=alignment([raster_audit(p,root,False) for p in paths])['comparisons']
            self.assertTrue(rows[0]['identical_extent_and_grid'])
            self.assertTrue(rows[1]['same_grid_lattice'])
            self.assertFalse(rows[1]['identical_extent_and_grid'])
            self.assertFalse(rows[2]['same_grid_lattice'])

    def test_cross_crs_and_singular_alignment(self):
        ref={'path':'WV2_AGB_WDRVI_masked.tif','transform':[2,0,650000,0,-2,3690000],'crs_wkt':rasterio.crs.CRS.from_epsg(26917).to_wkt(),'width':2,'height':2}
        other={**ref,'path':'other.tif','crs_wkt':rasterio.crs.CRS.from_epsg(4326).to_wkt()}
        row=alignment([ref,other])['comparisons'][1]
        self.assertEqual(row['origin_offset_reference_pixels'],[None,None])
        self.assertFalse(row['same_grid_lattice'])
        ref['transform']=[0,0,0,0,0,0]
        self.assertFalse(alignment([ref])['comparisons'][0]['same_grid_lattice'])

    def test_sampling_windows_do_not_overlap(self):
        for width,height in [(1,1),(100,70),(128,129),(320,320),(350,400)]:
            count=np.zeros((height,width),dtype='uint8')
            for w in sample_windows(width,height):
                rows,cols=w.toslices(); count[rows,cols]+=1
            self.assertLessEqual(count.max(),1)
            self.assertGreater(count.sum(),0)

    def test_geographic_area_not_reported(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); p=root/'x.tif'
            raster(p,np.ones((2,2),dtype='float32'),transform=from_origin(-79,33,.01,.01),crs='EPSG:4326')
            r=raster_audit(p,root,True)
            self.assertIsNone(r['projected_pixel_area_m2'])
            self.assertIsNone(r['bands'][0]['projected_valid_area_m2'])

    def test_vector_units_holes_invalid_and_missing_crs(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); p=root/'test.shp'
            good=Polygon([(0,0),(10,0),(10,10),(0,10)],holes=[[(2,2),(3,2),(3,3),(2,3)]])
            bad=Polygon([(20,0),(30,10),(20,10),(30,0)])
            with fiona.open(p,'w',driver='ESRI Shapefile',crs='EPSG:2264',schema={'geometry':'Polygon','properties':{'id':'int'}}) as dst:
                for i,g in enumerate([good,bad]): dst.write({'geometry':mapping(g),'properties':{'id':i}})
            rec,_=audit_vector(p,root)
            self.assertEqual(rec['hole_count'],1)
            self.assertEqual(rec['invalid_count'],1)
            self.assertAlmostEqual(rec['sum_feature_area_m2'],99*(1200/3937)**2)
            p.with_suffix('.prj').unlink()
            rec,_=audit_vector(p,root)
            self.assertIsNone(rec['sum_feature_area_m2'])
            self.assertIn('.prj',rec['missing_sidecars'])

    def test_cli_source_unchanged_and_failure_bundle(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); p=root/'WV2_AGB_WDRVI_masked.tif'
            raster(p,np.array([[0,1],[2,-9999]],dtype='float32'))
            (root/'broken.tif').write_bytes(b'not a TIFF')
            before=hashlib.sha256(p.read_bytes()).hexdigest()
            result=subprocess.run([sys.executable,str(Path(__file__).with_name('audit_marsh.py')),'--root',str(root),'--no-plots'],capture_output=True,text=True)
            self.assertEqual(result.returncode,2,result.stderr)
            folder=next((root/'results').iterdir())
            report=json.loads((folder/'audit.json').read_text())
            self.assertEqual(len(report['errors']),1)
            self.assertTrue((folder/'audit_return.zip').is_file())
            self.assertEqual(hashlib.sha256(p.read_bytes()).hexdigest(),before)


if __name__=='__main__':
    unittest.main(verbosity=2)
