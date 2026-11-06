#!/usr/bin/env python3
"""Stage 01 vector comparison and an explicitly provisional boundary-distance pilot."""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import csv
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import sys
import time
import xml.etree.ElementTree as ET
import fiona
import numpy as np
import shapely
from shapely.geometry import shape, mapping
from pyproj import CRS
from distance_pilot import analyze_pilot
from linework_checks import audit_lines

VERSION='0.1.0'
NAMES=['marshAreaPolygon','marshAreaPolygonSmall','marshAreaPolygonMerge','marshAreaPolygonMergeSmaller']


def polygon_parts(g):
    if g.is_empty: return []
    if g.geom_type=='Polygon': return [g]
    return [p for child in getattr(g,'geoms',[]) for p in polygon_parts(child)]


def nonpolygon_parts(g):
    if g.is_empty or g.geom_type=='Polygon': return []
    if hasattr(g,'geoms'): return [p for child in g.geoms for p in nonpolygon_parts(child)]
    return [g]


def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()


def read_features(path):
    with fiona.open(path) as ds:
        c=CRS.from_user_input(ds.crs_wkt or ds.crs)
        if c.to_epsg()!=32617:
            raise ValueError(f'{path.name}: expected EPSG:32617 for this configured pilot, got {c.to_string()}')
        return [(int(f.id),shape(f.geometry)) for f in ds if f.geometry is not None]


def write_csv(path,rows):
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]) if rows else [])
        if rows: w.writeheader(); w.writerows(rows)


def repair_dataset(pairs):
    repaired=[]; rows=[]; lower=[]
    for fid,raw in pairs:
        fixed=raw if raw.is_valid else shapely.make_valid(raw,method='linework',keep_collapsed=True)
        alternative=raw if raw.is_valid else shapely.make_valid(raw,method='structure',keep_collapsed=True)
        pp=polygon_parts(fixed); other=polygon_parts(alternative)
        pg=shapely.union_all(pp); alt=shapely.union_all(other)
        remnants=nonpolygon_parts(fixed)
        if not pg.is_valid: raise ValueError(f'Repair failed for FID {fid}')
        repaired.append((fid,pg)); lower.extend((fid,p) for p in remnants)
        rows.append({'source_fid_zero_based':fid,'source_valid':raw.is_valid,
                     'source_validity_reason':shapely.is_valid_reason(raw),
                     'raw_numeric_area_m2_not_validated':raw.area,'repaired_area_m2':pg.area,
                     'numeric_area_change_m2':pg.area-raw.area,
                     'raw_polygon_parts':len(polygon_parts(raw)),'repaired_polygon_parts':len(pp),
                     'raw_holes':sum(len(p.interiors) for p in polygon_parts(raw)),
                     'repaired_holes':sum(len(p.interiors) for p in pp),
                     'lower_dimension_parts':len(remnants),'lower_dimension_length_m':sum(p.length for p in remnants),
                     'method_symdiff_area_m2':pg.symmetric_difference(alt).area})
    union=shapely.union_all([g for _,g in repaired])
    return repaired,union,rows,lower


def write_layer(path,name,pairs):
    schema={'geometry':'Unknown','properties':{'source_fid':'int','role':'str'}}
    with fiona.open(path,'w',driver='GPKG',layer=name,crs='EPSG:32617',schema=schema) as dst:
        for fid,g in pairs:
            if not g.is_empty:
                dst.write({'geometry':mapping(g),'properties':{'source_fid':fid,'role':'geometry diagnostic; bank meaning unverified'}})


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,default=Path('marshAreaDigitization'))
    p.add_argument('--out',type=Path)
    p.add_argument('--pilot-fid',type=int,default=69,help='Zero-based source FID in marshAreaPolygon; default is reviewed candidate 69')
    p.add_argument('--resolutions',nargs='+',type=float,default=[0.5,1,2,5])
    a=p.parse_args(); src=a.source.expanduser().resolve()
    out=a.out.expanduser().resolve() if a.out else Path('results')/('01_geometry_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ'))
    if out.exists(): p.error('Output path already exists. Choose a new folder; nothing is overwritten.')
    if any(h<=0 for h in a.resolutions): p.error('Resolution must be positive.')
    if not src.is_dir(): p.error(f'Source directory does not exist: {src}')
    out.mkdir(parents=True)
    before={x.name:digest(x) for x in sorted(src.iterdir()) if x.is_file()}
    originals={}; repaired={}; unions={}; summaries=[]; feature_rows={}
    t=time.monotonic()
    for name in NAMES:
        print(f'Repair comparison: {name}',flush=True)
        pairs=read_features(src/(name+'.shp')); originals[name]=pairs
        rep,u,rows,lower=repair_dataset(pairs)
        repaired[name]=rep; unions[name]=u; feature_rows[name]=rows
        ps=polygon_parts(u)
        summaries.append({'dataset':name,'source_features':len(pairs),
                          'invalid_source_features':sum(not g.is_valid for _,g in pairs),
                          'repaired_invalid_features':sum(not g.is_valid for _,g in rep),
                          'raw_numeric_area_m2_not_validated':sum(g.area for _,g in pairs),
                          'repaired_feature_area_sum_m2':sum(g.area for _,g in rep),
                          'repaired_union_area_m2':u.area,'union_polygon_parts':len(ps),
                          'union_holes':sum(len(g.interiors) for g in ps),
                          'source_feature_holes':sum(r['raw_holes'] for r in rows),
                          'repaired_feature_holes':sum(r['repaired_holes'] for r in rows),
                          'max_abs_feature_numeric_area_change_m2':max(abs(r['numeric_area_change_m2']) for r in rows),
                          'method_symdiff_area_sum_m2':sum(r['method_symdiff_area_m2'] for r in rows),
                          'lower_dimension_parts':len(lower)})
        write_csv(out/(name+'_repair.csv'),rows)
        if lower: write_layer(out/'derived_geometry.gpkg',name+'_residuals',lower)
    full=unions[NAMES[0]]; small=unions[NAMES[1]]
    comparisons=[]
    for name in NAMES[1:]:
        u=unions[name]
        print(f'Comparing full footprint with {name}',flush=True)
        lost=full.difference(u).area; added=u.difference(full).area
        comparisons.append({'dataset':name,'full_minus_variant_m2':lost,
                            'variant_minus_full_m2':added,'sum_directional_difference_m2':lost+added,
                            'full_minus_variant_percent':100*lost/full.area})
    write_csv(out/'dataset_comparison.csv',summaries)
    write_csv(out/'footprint_differences.csv',comparisons)
    print('Checking linework and artificial frame',flush=True)
    lines=read_features(src/'marshAreaLine.shp')
    line_report=audit_lines(lines,full)
    (out/'linework_diagnostics.json').write_text(json.dumps(line_report,indent=2)+'\n')
    # A valid, complete mapped component avoids distance to source-feature seams.
    raw=dict(originals[NAMES[0]])[a.pilot_fid]
    if not raw.is_valid or raw.geom_type!='Polygon': raise ValueError('Pilot must be a valid source Polygon without repair.')
    component=min(polygon_parts(full),key=lambda g:g.symmetric_difference(raw).area if g.bounds==raw.bounds else abs(g.area-raw.area)+g.distance(raw))
    pilot_difference=component.symmetric_difference(raw).area
    if pilot_difference>1e-6: raise ValueError('Pilot source feature is not a standalone union polygon; select a complete component.')
    contacts=[]
    for fid,g in repaired[NAMES[0]]:
        if fid!=a.pilot_fid and g.intersects(raw):
            contacts.append({'fid':fid,'intersection_area_m2':g.intersection(raw).area,
                             'shared_boundary_m':g.boundary.intersection(raw.boundary).length})
    if contacts: raise ValueError(f'Pilot has source-feature contacts requiring inspection: {contacts}')
    pilot={'source_dataset':NAMES[0], 'source_fid_zero_based':a.pilot_fid,'vector_area_m2':raw.area,
           'perimeter_m':raw.length,'bounds':list(raw.bounds),'centroid_xy':list(raw.centroid.coords)[0],
           'holes':len(raw.interiors),'source_valid':raw.is_valid,'union_component_symdiff_m2':pilot_difference,
           'distance_from_full_extent_m':raw.distance(shapely.box(*full.bounds).boundary),
           'contacting_source_features':contacts,'variant_matches':[],
           'selection':'Reviewed computational pilot: valid source polygon, standalone mapped component, stable across versions, interior to mapped extent. Not a confirmed physical basin or representative sample.',
           'distance_definition':'Euclidean distance from sampled interior cell centres to all rings of this mapped polygon; boundary meaning not verified as tidal channel banks.'}
    for name in NAMES[1:]:
        choices=[(fid,j,g) for fid,u in repaired[name] for j,g in enumerate(polygon_parts(u))]
        fid,j,g=min(choices,key=lambda item:abs(item[2].area-raw.area)+item[2].distance(raw))
        pilot['variant_matches'].append({'dataset':name,'source_fid_zero_based':fid,'repaired_union_part_index_zero_based':j,
                                         'symdiff_area_m2':raw.symmetric_difference(g).area,
                                         'hausdorff_distance_m':raw.hausdorff_distance(g)})
    (out/'pilot_selection.json').write_text(json.dumps(pilot,indent=2)+'\n')
    for name in NAMES[:2]: write_layer(out/'derived_geometry.gpkg',name+'_linework_repair',repaired[name])
    write_layer(out/'derived_geometry.gpkg','full_union',[(0,full)])
    write_layer(out/'derived_geometry.gpkg','small_union',[(0,small)])
    write_layer(out/'derived_geometry.gpkg','pilot_candidate',[(a.pilot_fid,raw)])
    print('Calculating exact boundary distances on pilot grids',flush=True)
    metrics=analyze_pilot(raw,resolutions=tuple(a.resolutions),out_dir=out,crs='EPSG:32617')
    write_csv(out/'pilot_grid_metrics.csv',metrics)
    from plot_geometry import make_figures
    make_figures(out,full,small,raw,lines,metrics)
    after={x.name:digest(x) for x in sorted(src.iterdir()) if x.is_file()}
    if before!=after: raise RuntimeError('Source checksums changed during analysis.')
    lineage=[]
    for xml in sorted(src.glob('*.xml')):
        for el in ET.parse(xml).getroot().iter('Process'):
            lineage.append({'metadata_file':xml.name,'tool_name':el.attrib.get('ToolSource','').split('\\')[-1],
                            'date':el.attrib.get('Date'),'time':el.attrib.get('Time'),
                            'note':'Source processing command retained in original XML; absolute source-machine paths omitted here.'})
    provenance={'version':VERSION,'created_utc':datetime.now(timezone.utc).isoformat(),'elapsed_seconds':time.monotonic()-t,
                'source_directory_name':src.name,'source_sha256':before,'source_files_unchanged':before==after,
                'script_sha256':{f.name:digest(f) for f in Path(__file__).parent.glob('*.py')},
                'environment':{'python':sys.version,'platform':platform.platform(),'GEOS':shapely.geos_version_string,
                               'packages':{n:importlib.metadata.version(n) for n in ['numpy','scipy','shapely','fiona','rasterio','pyproj','matplotlib']}},
                'config':{'pilot_fid_zero_based':a.pilot_fid,'resolutions_m':a.resolutions,'crs':'EPSG:32617','precision_snap_applied_to_derived_geometry':False},
                'merged_shp_bytes_identical':before['marshAreaPolygonMerge.shp']==before['marshAreaPolygonMergeSmaller.shp'],
                'lineage':lineage,'limits':['No tidal-bank classification or physical-basin validation.','No concentration, deposition, drainage-density control, or vegetation association calculated.','Raw invalid polygon numeric areas are comparison diagnostics, not validated reference truth.','Union polygon parts are geometric representations, not hydrologic units.']}
    (out/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(f'Finished in {time.monotonic()-t:.1f} s: {out}',flush=True)

if __name__=='__main__': main()
